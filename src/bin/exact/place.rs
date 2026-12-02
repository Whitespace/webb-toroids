//! A solid put on a joint, exactly: its rotation, where every vertex is, which of its other faces
//! are joints again, and which of its own rotation axes are axis lines of the frame.
use crate::field::*;
use crate::frame::Frame;
use crate::geom::*;
use crate::model::{tri_frame, Model};
use crate::solids::Solid;

pub struct Exit {
    pub h: usize,
    pub port: u32,
    /// vertex 0 of the exit joint, relative to vertex 0 of the entry joint: exact (times zk::L)
    /// and in floating point
    pub off: crate::zk::ZV32,
    pub offf: V3,
    /// entered and left through antiparallel faces
    pub through: bool,
    /// ... which are the two bases of a prism or antiprism
    pub strut: bool,
}

pub struct Placed {
    pub solid: usize,
    pub f: usize,
    pub m: usize,
    /// coordinates of solids.txt -> frame coordinates relative to vertex 0 of the entry joint
    pub xf: Xf,
    pub exits: Vec<Exit>,
    /// (frame line, a point of the axis relative to vertex 0 of the entry joint). The point is the
    /// mean of the images of vertex 0 under the line's rotation, so its denominators stay small.
    pub axes: Vec<(usize, V3K)>,
    /// all vertices, relative to vertex 0 of the entry joint (kept for seeds only)
    pub pv: Vec<V3K>,
}

/// Put face `f` of solid `s` on joint `p` with its vertex `m` on the joint's vertex 0.
/// `mate`: the solid lies on the far side of the joint (it is glued onto the piece that presents
/// the joint); otherwise the joint is the solid's own face seen from outside.
pub fn place(fr: &Frame, lib: &[Solid], models: &[Option<Model>], p: u32, si: usize, f: usize, m: usize, mate: bool, keep: bool) -> Placed {
    let (s, md, port) = (&lib[si], models[si].as_ref().unwrap(), &fr.ports[p as usize]);
    let face = &s.faces[f];
    let k = face.len();
    let q = |i: usize| &md.v[face[(m + i) % k]];
    let src = tri_frame(fr, k, q(0), q(1), q(2)).unwrap();
    let e = &port.e;
    let (a, b) = if mate { (vneg(&e[k - 1]), vneg(&e[k - 2])) } else { (e[0], e[1]) };
    let dst = tri_frame(fr, k, &VZERO, &a, &vadd(&a, &b)).unwrap();
    let r = frame_map(&dst, &src);
    let t = vneg(&mvk(&r, q(0)));
    let pv: Vec<V3K> = md.v.iter().map(|x| vadd(&mvk(&r, x), &t)).collect();
    let rf = mmul(&mf(&r), &md.rf);
    let xf = Xf { r: rf, t: add(mv(&mf(&r), md.tf), vf(&t)) };
    let mut exits = Vec::new();
    let mut ev: Vec<V3K> = Vec::new();
    for (h, hf) in s.faces.iter().enumerate() {
        if h == f || fr.csc[hf.len()].is_none() { continue; }
        ev.clear();
        for i in 0..hf.len() { ev.push(vsub(&pv[hf[(i + 1) % hf.len()]], &pv[hf[i]])); }
        if let Some((pp, j)) = fr.port_of(&ev) {
            let through = dot(s.fnorm[h], s.fnorm[f]) < -1.0 + 1e-9;
            let off = pv[hf[j]];
            exits.push(Exit { h, port: pp, offf: vf(&off), off: crate::zk::zv32(&off), through, strut: through && hf.len() == k && s.v.len() == 2 * k });
        }
    }
    // own axes that are axis lines of the frame
    let mut axes = Vec::new();
    let cen = vadd(&mvk(&r, &md.cen), &t);
    let pvf: Vec<V3> = pv.iter().map(vf).collect();
    for &(u, order) in &s.axes {
        let ln = match fr.line_of(mv(&rf, u)) { Some(x) => x, None => continue };
        if order % fr.lines[ln].order != 0 { continue; }
        // exact: the frame's rotation about the line through the centroid maps the vertex set to itself
        let g = &fr.g[fr.lines[ln].rot];
        let gf = &fr.gf[fr.lines[ln].rot];
        let cf = vf(&cen);
        let ok = (0..pv.len()).all(|i| {
            let img = add(cf, mv(gf, sub(pvf[i], cf)));
            match pvf.iter().position(|x| dist(*x, img) < 1e-7) {
                Some(j) => vadd(&cen, &mvk(g, &vsub(&pv[i], &cen))) == pv[j],
                None => false,
            }
        });
        if ok {
            // a point of the axis that does not depend on how the vertices are numbered: the
            // least of the means of the vertex orbits under the line's rotation
            let o = fr.lines[ln].order;
            let mut best: Option<V3K> = None;
            for v in &pv {
                let mut pt = VZERO;
                let mut x = vsub(v, &cen);
                for _ in 0..o { pt = vadd(&pt, &x); x = mvk(g, &x); }
                let pt = vadd(&cen, &[pt[0].div_int(o as i64), pt[1].div_int(o as i64), pt[2].div_int(o as i64)]);
                if best.map_or(true, |b| pt < b) { best = Some(pt); }
            }
            axes.push((ln, best.unwrap()));
        }
    }
    Placed { solid: si, f, m, xf, exits, axes, pv: if keep { pv } else { Vec::new() } }
}
