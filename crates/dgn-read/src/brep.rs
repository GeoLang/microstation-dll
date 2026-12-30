//! Smart solids and smart surfaces (SPEC_v0.4 §B.22 to §B.34): cells that hold a Parasolid body
//! in elements of type 38, after the wireframe of the body.
//!
//! The body is XT neutral binary, cut in parts when it is long; the crate `vwx-xt` reads it and
//! makes its triangles. This module puts the parts together and places the triangles in the
//! design coordinates of the cell.
//!
//! Some bodies are of another modeller, ACIS (§B.34). Those are told apart, and not read yet.

use dgn_model::{Body, Point};
use glam::{DMat3, DVec3};

use crate::{le16, le64, lef64};
use crate::v8::RawElement;

/// The tag at +0x28 of the element a body starts in (§B.22); other type 38 elements hold data of
/// applications.
const BODY_TAG: &[u8] = b"rtSdpeRB";
/// ID of the linkage of a smart solid's cell with its extra scale (§B.24).
pub const SCALE_LINKAGE: u16 = 0x522E;
const DEPENDENCY_LINKAGE: u16 = 0x56D0;
/// The solids extent of a model that stores 0, in UOR (§B.27).
const DEFAULT_EXTENT: f64 = 4_294_967_296.0;
/// The size of the box Parasolid bodies live in, in body units: the solids extent of the model.
const SIZE_BOX: f64 = 1000.0;

/// A body starts in this element (§B.22).
pub fn starts(e: &RawElement) -> bool {
    matches!(e.kind(), 38 | 39) && e.u32(0x24) == 0 && e.bytes.get(0x28..0x30) == Some(BODY_TAG)
}

/// The Parasolid data that starts in the first of `elements` (§B.23): the length of all at
/// +0x34; a part of the length at +0x38 from +0x3C; then the number of further elements at +0x20,
/// each a part of the length at +0x20 from +0x28, numbered from 1 at +0x24. `None` when a part is
/// missing or the lengths do not add up.
pub fn data(elements: &[RawElement]) -> Option<Vec<u8>> {
    let first = elements.first()?;
    let more = elements.get(1..(first.u32(0x20) as usize).checked_add(1)?)?;
    let part = |e: &RawElement, at: usize, length: usize| -> Option<Vec<u8>> { Some(e.bytes.get(at..at.checked_add(length)?)?.to_vec()) };
    let mut out = part(first, 0x3C, first.u32(0x38) as usize)?;
    for (k, e) in more.iter().enumerate() {
        if e.kind() != 38 || e.u32(0x24) as usize != k + 1 { return None; }
        out.extend(part(e, 0x28, e.u32(0x20) as usize)?);
    }
    (out.len() == first.u32(0x34) as usize).then_some(out)
}

pub fn linked_body_id(cell: &RawElement) -> Option<u64> {
    // feature solids link their finished body as dependency type 3 of application 10000
    cell.linkages().into_iter()
        .find(|(id, l)| *id == DEPENDENCY_LINKAGE && l.len() >= 20 && le16(l, 4) == 10_000 && le16(l, 6) == 3 && le16(l, 10) == 1)
        .map(|(_, l)| le64(l, 12))
}

/// The first bytes of a body of the modeller ACIS (§B.34).
const ACIS: &[u8] = b"ACIS BinaryFile";

/// Why a body is not read, as counted in the design.
pub const UNREAD: &str = "Smart solid (wireframe shown)";
const UNREAD_ACIS: &str = "Smart solid of ACIS (wireframe shown)";

/// Where the body of `cell` lies (§B.27): `design point = origin + matrix · body point`. The cell
/// has a matrix at +0xA0, row by row, and an origin at +0xE8; the scale is that of the model's
/// solids `extent` (0: 2^32 UOR) times the one in the cell's linkage (0: none).
fn placement(cell: &RawElement, extent: f64) -> Option<(DMat3, DVec3)> {
    if cell.len() < 0x100 { return None; }
    let own = cell.linkages().into_iter().find(|(id, l)| *id == SCALE_LINKAGE && l.len() >= 16).map_or(0.0, |(_, l)| lef64(l, 8));
    let extent = if extent.is_finite() && extent > 0.0 { extent } else { DEFAULT_EXTENT };
    let scale = extent / SIZE_BOX * if own == 0.0 { 1.0 } else { own };
    let matrix = DMat3::from_cols_array(&std::array::from_fn(|k| cell.f64(0xA0 + 8 * k))).transpose() * scale;
    let origin = DVec3::new(cell.f64(0xE8), cell.f64(0xF0), cell.f64(0xF8));
    (matrix.is_finite() && origin.is_finite() && matrix.determinant() != 0.0).then_some((matrix, origin))
}

/// The points lie in the stored range of the cell, which is that of its wireframe (§B.27). A
/// check on the placement, with some room for what bulges between the lines. True without a range.
fn in_range(cell: &RawElement, points: &[Point]) -> bool {
    let (low, size) = cell.range();
    let room = 2.0 + 0.01 * size.iter().copied().max().unwrap_or(0) as f64;
    size == [0; 3] || points.iter().all(|p| (0..3).all(|k| {
        let from = low[k] as f64;
        p[k] >= from - room && p[k] <= from + size[k] as f64 + room
    }))
}

/// The body of `cell` in `data`, or what to count when it cannot be read or placed.
pub fn body(cell: &RawElement, data: &[u8], extent: f64) -> Result<Body, &'static str> {
    if data.starts_with(ACIS) { return Err(UNREAD_ACIS); }
    parasolid(cell, data, extent).ok_or(UNREAD)
}

fn parasolid(cell: &RawElement, data: &[u8], extent: f64) -> Option<Body> {
    let file = vwx_xt::parse(data).ok()?;
    // A layout that does not fit derails the reading; one that fits ends with the data.
    if file.len != data.len() { return None; }
    let mesh = vwx_xt::tessellate(&file);
    let (matrix, origin) = placement(cell, extent)?;
    let vertices: Vec<Point> = mesh.positions.iter().map(|&p| (matrix * DVec3::from_array(p) + origin).to_array()).collect();
    if mesh.triangles.is_empty() || !vertices.iter().flatten().all(|c| c.is_finite()) || !in_range(cell, &vertices) { return None; }
    // A mirrored body turns its triangles inside out.
    let mirrored = matrix.determinant() < 0.0;
    let triangles = mesh.triangles.iter().map(|&[a, b, c]| if mirrored { [a, c, b] } else { [a, b, c] }).collect();
    Some(Body { vertices, triangles, faces: mesh.faces, approximate: mesh.approximate, missing: mesh.skipped })
}
