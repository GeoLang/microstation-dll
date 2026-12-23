//! Parasolid XT neutral binary of bodies with flat faces, as smart solids hold it (SPEC_v0.4
//! §B.25, §B.26, §B.31).

use std::collections::BTreeMap;

/// The schema that lays out the nodes (§B.25).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Schema {
    S9008,
    S12006,
}

/// The double that stands for "no value".
const NULL: f64 = -31_415_800_000_000.0;

struct Writer(Vec<u8>);

impl Writer {
    fn node(&mut self, kind: u16, index: usize) -> &mut Self { self.0.extend(kind.to_be_bytes()); self.p(index) }
    fn u(&mut self, v: u8) -> &mut Self { self.0.push(v); self }
    fn d(&mut self, v: usize) -> &mut Self { self.0.extend((v as u32).to_be_bytes()); self }
    /// Pointers to nodes (0: null), stored plus one.
    fn p(&mut self, v: usize) -> &mut Self { self.0.extend((i16::try_from(v).unwrap() + 1).to_be_bytes()); self }
    fn none(&mut self, count: usize) -> &mut Self { for _ in 0..count { self.p(0); } self }
    fn f(&mut self, v: f64) -> &mut Self { self.0.extend(v.to_be_bytes()); self }
    fn v(&mut self, v: [f64; 3]) -> &mut Self { for c in v { self.f(c); } self }
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] { std::array::from_fn(|k| a[k] - b[k]) }
fn unit(a: [f64; 3]) -> [f64; 3] {
    let length = a.iter().map(|c| c * c).sum::<f64>().sqrt();
    a.map(|c| c / length)
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] { std::array::from_fn(|k| a[(k + 1) % 3] * b[(k + 2) % 3] - a[(k + 2) % 3] * b[(k + 1) % 3]) }

/// A body of `faces`, each the indices of its corners in `points`, counter-clockwise seen from
/// outside; a solid when every edge has two faces, a sheet otherwise.
pub fn body(schema: Schema, points: &[[f64; 3]], faces: &[&[usize]]) -> Vec<u8> {
    // The fins of all faces: face, start and end corner; and an edge per pair of corners.
    let mut fins = Vec::new();
    let mut first = Vec::new();
    for (f, corners) in faces.iter().enumerate() {
        first.push(fins.len());
        for k in 0..corners.len() { fins.push((f, corners[k], corners[(k + 1) % corners.len()])); }
    }
    let mut edges: Vec<Vec<usize>> = Vec::new();
    let mut known: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut edge_of = Vec::new();
    for (k, &(_, a, b)) in fins.iter().enumerate() {
        let edge = *known.entry((a.min(b), a.max(b))).or_insert_with(|| { edges.push(Vec::new()); edges.len() - 1 });
        edges[edge].push(k);
        edge_of.push(edge);
    }
    let solid = edges.iter().all(|e| e.len() == 2);

    let (face, looped, plane) = (|f: usize| 3 + 3 * f, |f: usize| 4 + 3 * f, |f: usize| 5 + 3 * f);
    let fin0 = 3 + 3 * faces.len();
    let edge0 = fin0 + fins.len();
    let vertex0 = edge0 + edges.len();
    let point0 = vertex0 + points.len();
    let line0 = point0 + points.len();
    // The neighbours of item k of n in a list that starts at index `base`.
    let next = |base: usize, k: usize, n: usize| if k + 1 < n { base + k + 1 } else { 0 };
    let previous = |base: usize, k: usize| if k > 0 { base + k - 1 } else { 0 };

    let (modeller, name) = match schema {
        Schema::S9008 => (": TRANSMIT FILE created by modeller version 901297", "SCH_901297_9008"),
        Schema::S12006 => (": TRANSMIT FILE created by modeller version 1700129", "SCH_1200000_12006"),
    };
    let mut w = Writer(b"PS\0\0".to_vec());
    w.0.extend((modeller.len() as u16).to_be_bytes());
    w.0.extend(modeller.bytes());
    w.0.extend((name.len() as u32).to_be_bytes());
    w.0.extend(name.bytes());
    w.d(0);
    // BODY, SHELL
    w.node(12, 1).d(100).none(2).p(plane(0)).p(line0).p(point0).p(0).f(1000.0).f(1e-8).none(3).u(1).p(0).u(if solid { 1 } else { 3 });
    if schema == Schema::S12006 { w.u(1); }
    w.p(2).none(4).p(edge0).p(vertex0);
    w.node(13, 2).d(1).p(0).p(1).p(0).p(face(0)).none(4);
    for (f, corners) in faces.iter().enumerate() {
        let [a, b, c] = [0, 1, 2].map(|k| points[corners[k]]);
        // FACE, PLANE, LOOP
        w.node(14, face(f)).d(2).p(0).f(NULL).p(if f + 1 < faces.len() { face(f + 1) } else { 0 }).p(if f > 0 { face(f - 1) } else { 0 });
        w.p(looped(f)).p(2).p(plane(f)).u(b'+').none(5);
        w.node(50, plane(f)).d(3).p(0).p(face(f)).none(3).u(b'+').v(a).v(unit(cross(sub(b, a), sub(c, b)))).v(unit(sub(b, a)));
        w.node(15, looped(f)).d(4).p(0).p(fin0 + first[f]).p(face(f)).p(0);
    }
    for (k, &(f, a, b)) in fins.iter().enumerate() {
        let (start, n) = (first[f], faces[f].len());
        let edge = &edges[edge_of[k]];
        let other = edge.iter().find(|&&o| o != k).map_or(0, |o| fin0 + o);
        let (_, from, to) = fins[edge[0]];
        w.node(17, fin0 + k);
        if schema == Schema::S12006 { w.p(0); }
        w.p(looped(f)).p(fin0 + start + (k - start + 1) % n).p(fin0 + start + (k - start + n - 1) % n);
        w.p(vertex0 + b).p(other).p(edge0 + edge_of[k]).none(2).u(if (from, to) == (a, b) { b'+' } else { b'-' });
    }
    for (k, edge) in edges.iter().enumerate() {
        w.node(16, edge0 + k).d(10 + k).p(0).f(NULL).p(fin0 + edge[0]).p(previous(edge0, k)).p(next(edge0, k, edges.len())).p(line0 + k).none(2).p(1);
    }
    for k in 0..points.len() {
        let fin = fins.iter().position(|&(_, _, end)| end == k).map_or(0, |i| fin0 + i);
        w.node(18, vertex0 + k).d(20 + k).p(0).p(fin).p(previous(vertex0, k)).p(next(vertex0, k, points.len())).p(point0 + k).f(NULL).p(1);
    }
    for (k, &p) in points.iter().enumerate() {
        w.node(29, point0 + k).d(30 + k).p(0).p(vertex0 + k).p(next(point0, k, points.len())).p(previous(point0, k)).v(p);
    }
    for (k, edge) in edges.iter().enumerate() {
        let (_, a, b) = fins[edge[0]];
        w.node(30, line0 + k).d(40 + k).p(0).p(edge0 + k).p(next(line0, k, edges.len())).p(previous(line0, k)).p(0).u(b'+').v(points[a]).v(unit(sub(points[b], points[a])));
    }
    w.0.extend([0, 1, 0, 1]);
    w.0
}

/// The rectangular sheet of §B.31: 0.2 x 0.1 body units in the plane z = 0.
pub fn sheet(schema: Schema) -> Vec<u8> {
    body(schema, &[[0.0, 0.0, 0.0], [0.2, 0.0, 0.0], [0.2, 0.1, 0.0], [0.0, 0.1, 0.0]], &[&[0, 1, 2, 3]])
}

/// A solid box from the origin.
pub fn cuboid(schema: Schema, [x, y, z]: [f64; 3]) -> Vec<u8> {
    let points = [[0.0, 0.0, 0.0], [x, 0.0, 0.0], [x, y, 0.0], [0.0, y, 0.0], [0.0, 0.0, z], [x, 0.0, z], [x, y, z], [0.0, y, z]];
    body(schema, &points, &[&[0, 3, 2, 1], &[4, 5, 6, 7], &[0, 1, 5, 4], &[1, 2, 6, 5], &[2, 3, 7, 6], &[3, 0, 4, 7]])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_example_of_the_specification_byte_for_byte() {
        for (schema, length, crc) in [(Schema::S12006, 1077, 0x6664_0a76), (Schema::S9008, 1065, 0xeeba_2232)] {
            let data = sheet(schema);
            let mut sum = flate2::Crc::new();
            sum.update(&data);
            assert_eq!((data.len(), sum.sum()), (length, crc), "{schema:?}");
        }
    }
}
