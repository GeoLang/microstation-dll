//! Coverage added with `SPEC_v0.4`: the Parasolid bodies of smart solids and surfaces, and shared
//! cell definitions with the flag of a table. Files are written in the test.

use dgn_export::Scene;
use dgn_model::{Body, Cell, Design, Geometry, Point};
use dgn_read::synth::v8::*;
use dgn_read::synth::xt::{cuboid, sheet, Schema};

const IDENTITY: [f64; 9] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
/// A quarter turn about z, row by row: rows and columns mixed up would turn the other way.
const QUARTER: [f64; 9] = [0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0];

fn scene(design: &Design) -> Scene { dgn_export::scene(design).unwrap() }

fn info<'a>(scene: &'a Scene, key: &str) -> &'a str {
    scene.info.iter().find(|(k, _)| k == key).map_or_else(|| panic!("no {key} in {:?}", scene.info), |(_, v)| v.as_str())
}

fn triangles(scene: &Scene) -> usize { scene.layers.iter().map(|l| l.indices.len() / 3).sum() }

/// A 3D design with the solids extent `extent` (UOR), 1000 UOR per metre.
fn file(extent: f64) -> File {
    let mut f = File::new(1000.0, 1.0, 1.0, [0.0; 3]);
    f.header = model_header_stream_of_solids(1000.0, extent);
    f
}

/// The elements of a smart solid: its cell, one line of wireframe, the elements of the body.
fn smart(matrix: [f64; 9], origin: [f64; 3], scale: f64, body: Vec<Vec<u8>>) -> Vec<Vec<u8>> {
    let mut out = vec![
        smart_solid_cell(5, 1 + body.len() as u32, matrix, origin, scale),
        element(3, 0x5000, 5, shown(D3, 0), &doubles(&[0.0, 0.0, 0.0, 1000.0, 0.0, 0.0]), &[]),
    ];
    out.extend(body);
    out
}

fn design(extent: f64, elements: Vec<Vec<u8>>) -> Design {
    let mut f = file(extent);
    for e in elements { f.graphic(e); }
    dgn_read::read(&f.bytes()).unwrap()
}

fn cell(design: &Design) -> &Cell {
    let Geometry::Cell(cell) = &design.models[0].elements[0].geometry else { panic!("no cell") };
    cell
}

/// The body has exactly these corners, within a thousandth of a UOR.
fn has_corners(body: &Body, corners: &[Point]) -> bool {
    let near = |a: &Point, b: &Point| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-3);
    corners.iter().all(|c| body.vertices.iter().any(|v| near(v, c))) && body.vertices.iter().all(|v| corners.iter().any(|c| near(v, c)))
}

/// Positive when the triangles face outwards.
fn volume(body: &Body) -> f64 {
    body.triangles.iter().map(|t| {
        let [a, b, c] = t.map(|i| body.vertices[i as usize]);
        (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6.0
    }).sum()
}

#[test]
fn bodies_are_placed_by_the_cell_and_the_solids_extent() {
    let origin = [1000.0, 2000.0, 300.0];
    let small = QUARTER.map(|v| v * 0.01);
    // Extent, matrix, the scale of the cell's linkage, and the corners (§B.31).
    let cases: [(f64, [f64; 9], f64, [[f64; 2]; 4]); 3] = [
        (1e9, QUARTER, 0.0, [[1000.0, 2000.0], [1000.0, 202_000.0], [-99_000.0, 202_000.0], [-99_000.0, 2000.0]]),
        (0.0, QUARTER, 0.0, [[1000.0, 2000.0], [1000.0, 860_993.4592], [-428_496.7296, 860_993.4592], [-428_496.7296, 2000.0]]),
        (1e7, small, 429.496_729_6, [[1000.0, 2000.0], [1000.0, 10_589.9346], [-3294.9673, 10_589.9346], [-3294.9673, 2000.0]]),
    ];
    for schema in [Schema::S9008, Schema::S12006] {
        for (extent, matrix, scale, corners) in cases {
            // In one element, and cut in two and in many.
            for size in [usize::MAX, 500, 97] {
                let design = design(extent, smart(matrix, origin, scale, body_elements(&sheet(schema), size)));
                let cell = cell(&design);
                assert!(cell.brep && cell.bodies.len() == 1 && cell.bodies_unread == 0, "{schema:?} {extent} {size}");
                let body = &cell.bodies[0];
                assert_eq!((body.faces, body.triangles.len(), body.approximate, body.missing), (1, 2, 0, 0));
                assert!(has_corners(body, &corners.map(|[x, y]| [x, y, 300.0])), "{schema:?} {extent}: {:?}", body.vertices);
            }
        }
    }
}

#[test]
fn a_smart_solid_shows_its_faces_and_not_its_wireframe() {
    let design = design(1e6, smart(IDENTITY, [0.0; 3], 0.0, body_elements(&cuboid(Schema::S12006, [2.0, 3.0, 4.0]), usize::MAX)));
    let body = &cell(&design).bodies[0];
    assert_eq!((body.faces, body.triangles.len()), (6, 12));
    // 1000 UOR per body unit: 24 m3, turned outwards.
    assert!((volume(body) / 24e9 - 1.0).abs() < 1e-9, "{}", volume(body));
    let s = scene(&design);
    assert_eq!(triangles(&s), 12, "the faces only");
    assert_eq!(info(&s, "DGN elements"), "Cell: 1");
    assert_eq!(info(&s, "DGN skipped elements"), "0");
    assert!(s.layers[0].props[0].1.contains("\"Smart solid\":\"6 faces\""), "{}", s.layers[0].props[0].1);
}

fn feature_solid(body_id: u64, components: Vec<Vec<u8>>, control: Vec<Vec<u8>>) -> Design {
    let mut cell = smart_solid_cell(5, components.len() as u32, IDENTITY, [0.0; 3], 0.0);
    cell.extend([0x0B, 0x10, 0xD0, 0x56, 0x10, 0x27, 3, 0, 0, 2, 1, 0]);
    cell.extend(body_id.to_le_bytes());
    cell.extend([0; 4]);
    let mut f = file(1e6);
    f.graphic(with_strings(cell, &[]));
    for e in components { f.graphic(e); }
    for e in control { f.control(e); }
    dgn_read::read(&f.bytes()).unwrap()
}

fn control_body(id: u64, size: usize) -> Vec<Vec<u8>> {
    let mut body = body_elements(&cuboid(Schema::S12006, [2.0, 3.0, 4.0]), size);
    body[0][0] = 39;
    body[0][0x10..0x18].copy_from_slice(&id.to_le_bytes());
    body
}

fn modelling_steps() -> Vec<Vec<u8>> {
    let mut steps: Vec<Vec<u8>> = (1..=70).rev().map(|below| {
        let mut step = element(2, 0x7000, 5, shown(D3, 0), &shared_data(IDENTITY, [0.0; 3]), &[]);
        step[0x68..0x6C].copy_from_slice(&(below as u32).to_le_bytes());
        step
    }).collect();
    steps.push(element(3, 0x5000, 5, shown(D3, 0), &doubles(&[0.0, 0.0, 0.0, 1000.0, 0.0, 0.0]), &[]));
    steps
}

#[test]
fn a_feature_solid_shows_its_linked_body_and_not_its_modelling_steps() {
    for size in [usize::MAX, 500] {
        let control = [control_body(76, usize::MAX), control_body(77, size)].concat();
        let design = feature_solid(77, modelling_steps(), control);
        let cell = cell(&design);
        assert!(cell.brep && cell.bodies_unread == 0 && cell.children.is_empty(), "{size}");
        assert!((volume(&cell.bodies[0]) / 24e9 - 1.0).abs() < 1e-9, "{size}");
        let s = scene(&design);
        assert_eq!((triangles(&s), info(&s, "DGN skipped elements")), (12, "0"), "{size}");
    }
}

#[test]
fn a_feature_solid_whose_linked_body_is_incomplete_shows_its_wireframe() {
    let mut control = control_body(77, 500);
    control.pop();
    let line = element(3, 0x5000, 5, shown(D3, 0), &doubles(&[0.0, 0.0, 0.0, 1000.0, 0.0, 0.0]), &[]);
    let design = feature_solid(77, vec![line], control);
    let cell = cell(&design);
    assert!(cell.brep && cell.bodies.is_empty() && cell.bodies_unread == 1 && cell.children.len() == 1);
    assert_eq!(info(&scene(&design), "DGN skipped elements"), "Smart solid (wireframe shown): 1");
}

#[test]
fn extended_elements_with_a_size_are_counted_as_skipped() {
    let mut terrain = element(106, 0x1000, 5, shown(D3, 0), &[0; 8], &[]);
    set_range(&mut terrain, [0; 3], [1000, 1000, 0]);
    let line = element(3, 0x1000, 5, shown(D3, 0), &doubles(&[0.0, 0.0, 0.0, 1000.0, 0.0, 0.0]), &[]);
    let design = design(1e6, vec![terrain, line]);
    assert_eq!(info(&scene(&design), "DGN skipped elements"), "Extended element: 1");
}

#[test]
fn a_mirrored_solid_still_faces_outwards() {
    let mirror = [-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
    let design = design(1e6, smart(mirror, [0.0; 3], 0.0, body_elements(&cuboid(Schema::S9008, [2.0, 3.0, 4.0]), usize::MAX)));
    assert!((volume(&cell(&design).bodies[0]) / 24e9 - 1.0).abs() < 1e-9);
}

#[test]
fn a_body_that_cannot_be_read_shows_its_wireframe() {
    let whole = body_elements(&cuboid(Schema::S12006, [1.0; 3]), 500);
    assert!(whole.len() > 3);
    let mut missing = whole.clone();
    missing.pop();
    let mut swapped = whole.clone();
    swapped.swap(1, 2);
    let mut length = whole.clone();
    length[0][0x34] ^= 1;
    // The type of the first node, after the schema name and the user field size.
    let mut data = cuboid(Schema::S12006, [1.0; 3]);
    let name = b"SCH_1200000_12006";
    let node = data.windows(name.len()).position(|w| w == name).unwrap() + name.len() + 4;
    assert_eq!(data[node..node + 2], [0, 12]);
    data[node] = 0xFF;
    let damaged = body_elements(&data, 500);
    // Data after the end of the body.
    let mut data = cuboid(Schema::S12006, [1.0; 3]);
    data.extend([0; 8]);
    let longer = body_elements(&data, 500);
    // A line of 1 m as the stored range, far from the body.
    let mut elsewhere = smart(IDENTITY, [5e6, 0.0, 0.0], 0.0, whole.clone());
    set_range(&mut elsewhere[0], [0; 3], [1000, 0, 0]);
    let files = [missing, swapped, length, damaged, longer].map(|body| smart(IDENTITY, [0.0; 3], 0.0, body)).into_iter().chain([elsewhere]);
    for (k, elements) in files.enumerate() {
        let design = design(1e6, elements);
        let cell = cell(&design);
        assert!(cell.brep && cell.bodies.is_empty() && cell.bodies_unread == 1, "{k}");
        let s = scene(&design);
        assert_eq!(info(&s, "DGN skipped elements"), "Smart solid (wireframe shown): 1", "{k}");
        assert!(triangles(&s) > 0 && s.layers[0].props[0].1.contains("wireframe shown"), "{k}");
    }
}

#[test]
fn a_body_of_acis_is_counted_apart_and_shows_its_wireframe() {
    let data = [b"ACIS BinaryFile".to_vec(), 600i32.to_le_bytes().to_vec(), vec![0; 100]].concat();
    let design = design(1e6, smart(IDENTITY, [0.0; 3], 0.0, body_elements(&data, usize::MAX)));
    let cell = cell(&design);
    assert!(cell.brep && cell.bodies.is_empty() && cell.bodies_unread == 1);
    let s = scene(&design);
    assert_eq!(info(&s, "DGN skipped elements"), "Smart solid of ACIS (wireframe shown): 1");
    assert!(triangles(&s) > 0);
}

#[test]
fn other_data_of_type_38_is_not_a_body() {
    // The tag of parameter values, and data of an application (a number at +0x24).
    let values = [vec![0u8; 8], b" tsPMtsP".to_vec(), vec![0; 40]].concat();
    let other = [vec![0, 0, 0, 0, 1, 0, 0, 0], b"rtSdpeRB".to_vec(), vec![0; 40]].concat();
    for data in [values, other] {
        let design = design(1e6, smart(IDENTITY, [0.0; 3], 0.0, vec![element(38, 0x4000, 0, None, &data, &[])]));
        assert!(!cell(&design).brep);
        assert_eq!(info(&scene(&design), "DGN skipped elements"), "0");
    }
}

#[test]
fn a_cell_around_smart_solids_is_a_plain_cell() {
    let solid = |x: f64| smart(IDENTITY, [x, 0.0, 0.0], 0.0, body_elements(&cuboid(Schema::S12006, [1.0; 3]), usize::MAX));
    let mut parts = [solid(0.0), solid(5000.0)].concat();
    for e in &mut parts { e[3] |= 0x40; }
    let mut outer = element(2, 0x3000, 5, shown(D3, 0), &shared_data(IDENTITY, [0.0; 3]), &[]);
    outer[0x68..0x6C].copy_from_slice(&(parts.len() as u32).to_le_bytes());
    parts.insert(0, outer);
    let design = design(1e6, parts);
    let around = cell(&design);
    assert!(!around.brep && around.bodies.is_empty() && around.children.len() == 2);
    let bodies: usize = around.children.iter().map(|c| if let Geometry::Cell(c) = &c.geometry { c.bodies.len() } else { 0 }).sum();
    assert_eq!((bodies, triangles(&scene(&design))), (2, 24));
}

#[test]
fn shared_cell_definitions_with_the_flag_of_a_table_have_their_components() {
    let mut f = file(1e6);
    // The definition (flags 0x3400, as in files) with a smart solid, placed at (10, 0, 0) m.
    f.table(element(34, 0x3400, 0, shown(D3, 0), &shared_data(IDENTITY, [0.0; 3]), &[(1, "BLOCK")]));
    for mut e in smart(IDENTITY, [0.0; 3], 0.0, body_elements(&cuboid(Schema::S9008, [1.0, 2.0, 3.0]), 300)) {
        e[3] |= 0x40;
        f.table(e);
    }
    // A definition without anything the reader knows.
    f.table(element(34, 0x3400, 0, shown(D3, 0), &shared_data(IDENTITY, [0.0; 3]), &[(1, "OTHER")]));
    for (name, x) in [("BLOCK", 10_000.0), ("OTHER", 0.0)] {
        f.graphic(element(35, 0x1000, 5, shown(D3, 0), &shared_data(IDENTITY, [x, 0.0, 0.0]), &[(1, name)]));
    }
    let design = dgn_read::read(&f.bytes()).unwrap();
    assert_eq!(design.shared_cells.iter().map(|d| d.children.len()).collect::<Vec<_>>(), [1, 0]);
    let s = scene(&design);
    assert_eq!(triangles(&s), 12);
    assert_eq!(info(&s, "DGN skipped elements"), "Shared cell with an empty definition: 1");
    let p = s.world_origin;
    let xs: Vec<f64> = s.layers[0].positions.chunks_exact(3).map(|v| f64::from(v[0]) + p[0]).collect();
    let (low, high) = xs.iter().fold((f64::MAX, f64::MIN), |(l, h), &x| (l.min(x), h.max(x)));
    assert!((low - 10.0).abs() < 1e-6 && (high - 11.0).abs() < 1e-6, "{low} {high}");
}
