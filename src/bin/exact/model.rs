//! Exact coordinates for the solids of `solids.txt`, where they exist in K.
//!
//! A star solid has a pose with every edge along a star line; its vertices are then sums of
//! exact star vectors. Any other solid gets exact coordinates if it can be covered by star
//! solids glued face to face (an augmented, elongated or gyrate solid: its vertex set is the
//! union of the vertex sets of the parts). Each part after the first is placed exactly on three
//! vertices that are already exact. Every model is checked: all edges have squared length
//! exactly 1 and the exact coordinates agree with the floating-point solid to 1e-9.
use crate::field::*;
use crate::frame::Frame;
use crate::geom::*;
use crate::solids::Solid;

pub struct Model {
    /// vertex i in the model pose; vertex 0 of a star solid is the origin
    pub v: Vec<V3K>,
    /// model pose = rf * (coordinates of solids.txt) + tf
    pub rf: M3,
    pub tf: V3,
    pub cen: V3K,
    pub star: bool,
}

fn inv3(m: &M3) -> M3 {
    let c = |i: usize, j: usize| {
        let (a, b) = ((i + 1) % 3, (i + 2) % 3);
        let (p, q) = ((j + 1) % 3, (j + 2) % 3);
        m[a][p] * m[b][q] - m[a][q] * m[b][p]
    };
    let det = m[0][0] * c(0, 0) + m[0][1] * c(0, 1) + m[0][2] * c(0, 2);
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 { o[j][i] = c(i, j) / det; } }
    o
}

/// The exact orthonormal frame of three consecutive vertices of a regular k-gon:
/// (first edge, normal x first edge, normal), normal by the right-hand rule of the turn.
pub fn tri_frame(fr: &Frame, k: usize, a: &V3K, b: &V3K, c: &V3K) -> Option<[V3K; 3]> {
    let csc = fr.csc[k]?;
    let e1 = vsub(b, a);
    let n = vscale(&vcross(&e1, &vsub(c, b)), &csc);
    Some([e1, vcross(&n, &e1), n])
}

fn star_model(s: &Solid, fr: &Frame) -> Option<Model> {
    let f0 = &s.faces[0];
    let e1 = unit(sub(s.v[f0[1]], s.v[f0[0]]));
    let e2 = unit(sub(s.v[f0[f0.len() - 1]], s.v[f0[0]]));
    let c = dot(e1, e2);
    let ai = inv3(&from_cols(e1, e2, cross(e1, e2)));
    let on_star = |d: V3| fr.starf.iter().position(|x| dist(*x, d) < 1e-9);
    for u in &fr.starf {
        for w in &fr.starf {
            if (dot(*u, *w) - c).abs() > 1e-9 { continue; }
            let r = mmul(&from_cols(*u, *w, cross(*u, *w)), &ai);
            if !s.edges.iter().all(|&(a, b)| on_star(mv(&r, sub(s.v[b], s.v[a]))).is_some()) { continue; }
            // exact vertices: walk the edge graph from vertex 0
            let mut v: Vec<Option<V3K>> = vec![None; s.v.len()];
            v[0] = Some(VZERO);
            let mut todo = vec![0usize];
            while let Some(a) = todo.pop() {
                for &(p, q) in &s.edges {
                    let b = if p == a { q } else if q == a { p } else { continue };
                    let step = fr.star[on_star(mv(&r, sub(s.v[b], s.v[a]))).unwrap()];
                    let pos = vadd(&v[a].unwrap(), &step);
                    match v[b] {
                        None => { v[b] = Some(pos); todo.push(b); }
                        Some(x) => assert_eq!(x, pos, "edge loop of {} does not close exactly", s.name),
                    }
                }
            }
            let v: Vec<V3K> = v.into_iter().map(|x| x.unwrap()).collect();
            let tf = scale(mv(&r, s.v[0]), -1.0);
            return Some(finish(s, v, r, tf, true));
        }
    }
    None
}

fn finish(s: &Solid, v: Vec<V3K>, rf: M3, tf: V3, star: bool) -> Model {
    for &(a, b) in &s.edges {
        let d = vsub(&v[b], &v[a]);
        assert_eq!(vdot(&d, &d), K::ONE, "an edge of {} is not exactly of length 1", s.name);
    }
    for (i, p) in v.iter().enumerate() {
        assert!(dist(vf(p), add(mv(&rf, s.v[i]), tf)) < 1e-9, "exact and floating-point {} disagree", s.name);
    }
    let mut cen = VZERO;
    for p in &v { cen = vadd(&cen, p); }
    let n = v.len() as i64;
    let cen = [cen[0].div_int(n), cen[1].div_int(n), cen[2].div_int(n)];
    Model { v, rf, tf, cen, star }
}

/// Every way the vertex set of `a` sits inside the vertex set of `t` by a rotation and a shift:
/// for each, the vertex map and the motion (coordinates of `t` = r * coordinates of `a` + sh).
fn embeddings(a: &Solid, t: &Solid) -> Vec<(Vec<usize>, M3, V3)> {
    let mut out: Vec<(Vec<usize>, M3, V3)> = Vec::new();
    if a.v.len() > t.v.len() { return out; }
    let f = &a.faces[0];
    let (a0, a1, a2) = (a.v[f[0]], a.v[f[1]], a.v[f[2]]);
    let d02 = dist(a0, a2);
    let fa = { let e1 = unit(sub(a1, a0)); let e3 = unit(cross(e1, sub(a2, a0))); from_cols(e1, cross(e3, e1), e3) };
    let n = t.v.len();
    let near = |p: V3| t.v.iter().position(|q| dist(*q, p) < 1e-6);
    for i in 0..n { for j in 0..n {
        if j == i || (dist(t.v[i], t.v[j]) - 1.0).abs() > 1e-6 { continue; }
        for k in 0..n {
            if k == i || k == j || (dist(t.v[j], t.v[k]) - 1.0).abs() > 1e-6 || (dist(t.v[i], t.v[k]) - d02).abs() > 1e-6 { continue; }
            let e1 = unit(sub(t.v[j], t.v[i]));
            let e3 = unit(cross(e1, sub(t.v[k], t.v[i])));
            let r = mmul(&from_cols(e1, cross(e3, e1), e3), &mt(&fa));
            let sh = sub(t.v[i], mv(&r, a0));
            let map: Option<Vec<usize>> = a.v.iter().map(|p| near(add(mv(&r, *p), sh))).collect();
            if let Some(m) = map {
                let mut key = m.clone();
                key.sort();
                if !out.iter().any(|(o, _, _)| { let mut k2 = o.clone(); k2.sort(); k2 == key }) { out.push((m, r, sh)); }
            }
        }
    } }
    out
}

fn cover_model(ti: usize, lib: &[Solid], models: &[Option<Model>], fr: &Frame) -> Option<Model> {
    let t = &lib[ti];
    let mut emb: Vec<(usize, Vec<usize>, M3, V3)> = Vec::new();
    for (ai, a) in lib.iter().enumerate() {
        if ai == ti || !models[ai].as_ref().map_or(false, |m| m.star) { continue; }
        for (m, r, sh) in embeddings(a, t) { emb.push((ai, m, r, sh)); }
    }
    if emb.is_empty() { return None; }
    // the largest part fixes the pose
    let first = (0..emb.len()).max_by_key(|&i| (emb[i].1.len(), std::cmp::Reverse(i))).unwrap();
    let (ai, map, r, sh) = &emb[first];
    let ma = models[*ai].as_ref().unwrap();
    let rf = mmul(&ma.rf, &mt(r));
    let tf = sub(ma.tf, mv(&rf, *sh));
    let mut v: Vec<Option<V3K>> = vec![None; t.v.len()];
    for (i, &j) in map.iter().enumerate() { v[j] = Some(ma.v[i]); }
    loop {
        let mut progress = false;
        for (bi, map, _, _) in &emb {
            if map.iter().all(|&j| v[j].is_some()) { continue; }
            let (b, mb) = (&lib[*bi], models[*bi].as_ref().unwrap());
            // a face of the part whose vertices are all exact already
            for h in &b.faces {
                if !h.iter().all(|&i| v[map[i]].is_some()) { continue; }
                let k = h.len();
                let src = match tri_frame(fr, k, &mb.v[h[0]], &mb.v[h[1]], &mb.v[h[2]]) { Some(x) => x, None => continue };
                let p0 = v[map[h[0]]].unwrap();
                let dst = tri_frame(fr, k, &p0, &v[map[h[1]]].unwrap(), &v[map[h[2]]].unwrap()).unwrap();
                let rot = frame_map(&dst, &src);
                for i in 0..b.v.len() {
                    let p = vadd(&p0, &mvk(&rot, &vsub(&mb.v[i], &mb.v[h[0]])));
                    if dist(vf(&p), add(mv(&rf, t.v[map[i]]), tf)) > 1e-9 { return None; }
                    match v[map[i]] {
                        None => v[map[i]] = Some(p),
                        Some(x) => if x != p { return None; },
                    }
                }
                progress = true;
                break;
            }
        }
        if v.iter().all(|x| x.is_some()) { break; }
        if !progress { return None; }
    }
    let v: Vec<V3K> = v.into_iter().map(|x| x.unwrap()).collect();
    for &(a, b) in &t.edges {
        let d = vsub(&v[b], &v[a]);
        if vdot(&d, &d) != K::ONE { return None; }
    }
    Some(finish(t, v, rf, tf, false))
}

pub fn build(lib: &[Solid], fr: &Frame) -> Vec<Option<Model>> {
    let mut models: Vec<Option<Model>> = lib.iter().map(|s| star_model(s, fr)).collect();
    for ti in 0..lib.len() {
        if models[ti].is_none() { models[ti] = cover_model(ti, lib, &models, fr); }
    }
    models
}
