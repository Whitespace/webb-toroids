//! Hull-first ("pinned") search: the convex hull is given, so the group is known from the first
//! piece on. This file holds the geometry of the hull: its planes, the poses in which an on-axis
//! piece can touch it, and the tests a chain piece must pass to stay inside it.
use crate::geom::*;
use crate::solids::Solid;
use crate::validate::support_planes;

/// A convex polyhedron invariant under the icosahedral rotation group `grp` about the origin.
pub struct Hull {
    pub v: Vec<V3>,
    /// face planes, outward unit normal and offset: the hull is { x : n.x <= c for all planes }
    pub planes: Vec<(V3, f64)>,
    pub rc: f64,
    pub rin: f64,
    /// number of corners of each face, sorted (what `validate` reports as `hull_faces`)
    pub nface: Vec<usize>,
    /// the 60 rotations, identity first
    pub grp: Vec<Xf>,
    /// the 31 axis lines of the group: direction and order
    pub axes: Vec<(V3, usize)>,
    /// the vertices orbit by orbit: squared distance from the centre, then the vertices
    pub orb: Vec<(f64, Vec<V3>)>,
}

/// The icosahedral rotation group in the frame of the hull catalogue (the same generators as
/// `build_tables` uses for its angle table).
pub fn icos() -> Vec<Xf> {
    let phi = (1.0 + 5f64.sqrt()) / 2.0;
    let o0 = [0.0; 3];
    closure(&[Xf::about(o0, unit([0.0, 1.0, phi]), 0.4 * std::f64::consts::PI), Xf::about(o0, unit([1.0, 1.0, 1.0]), 2.0 * std::f64::consts::PI / 3.0)], 60).unwrap()
}

pub fn load(path: &str) -> Hull {
    let txt = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("--hull {}: {}", path, e));
    let mut v: Vec<V3> = Vec::new();
    for l in txt.lines() {
        let c: Vec<f64> = l.split_whitespace().filter_map(|x| x.parse().ok()).collect();
        // a list rounded to nine decimals can hold a point twice
        if c.len() == 3 && !v.iter().any(|x| dist(*x, [c[0], c[1], c[2]]) < 1e-6) { v.push([c[0], c[1], c[2]]); }
    }
    assert!(v.len() >= 4, "--hull {}: no vertex list", path);
    let grp = icos();
    assert_eq!(grp.len(), 60);
    for g in &grp { for p in &v { let q = mv(&g.r, *p); assert!(v.iter().any(|x| dist(*x, q) < 1e-6), "--hull {}: the vertex list is not invariant under the icosahedral group in the catalogue frame", path); } }
    let rs: Vec<M3> = grp.iter().map(|x| x.r).collect();
    let axes = group_axes(&rs);
    assert_eq!(axes.len(), 31);
    // every hull edge has length 1, so the faces are the supporting planes through unit pairs
    let mut planes: Vec<(V3, f64)> = Vec::new();
    for i in 0..v.len() { for j in 0..i {
        let d = sub(v[i], v[j]);
        if (dot(d, d) - 1.0).abs() > 1e-6 { continue; }
        for (n, c) in support_planes(&v, v[i], v[j], [0.0; 3]) {
            if !planes.iter().any(|(m, k)| (k - c).abs() < 1e-6 && dist(*m, n) < 1e-6) { planes.push((n, c)); }
        }
    } }
    assert!(planes.len() >= 4, "--hull {}: no faces found (are the edges unit?)", path);
    for p in &v { assert!(planes.iter().all(|(n, c)| dot(*n, *p) - c < 1e-6), "--hull {}: a listed point is outside the planes found", path); }
    for p in &v { assert!(planes.iter().filter(|(n, c)| (dot(*n, *p) - c).abs() < 1e-6).count() >= 3, "--hull {}: a listed point is not a vertex of the hull", path); }
    let mut nface: Vec<usize> = planes.iter().map(|(n, c)| v.iter().filter(|p| (dot(*n, **p) - c).abs() < 1e-6).count()).collect();
    nface.sort();
    let rc = v.iter().map(|p| norm(*p)).fold(0.0, f64::max);
    let rin = planes.iter().map(|x| x.1).fold(f64::MAX, f64::min);
    let mut orb: Vec<(f64, Vec<V3>)> = Vec::new();
    let mut seen = vec![false; v.len()];
    for i in 0..v.len() {
        if seen[i] { continue; }
        let mut o: Vec<V3> = Vec::new();
        for g in &grp {
            let q = mv(&g.r, v[i]);
            let j = v.iter().position(|x| dist(*x, q) < 1e-6).unwrap();
            if !seen[j] { seen[j] = true; o.push(v[j]); }
        }
        orb.push((dot(v[i], v[i]), o));
    }
    Hull { v, planes, rc, rin, nface, grp, axes, orb }
}

impl Hull {
    /// True if the piece (solid `s` placed by `x`) has a point outside the hull (beyond 1e-6).
    /// Spheres first: the inscribed sphere must be inside, and a piece whose circumscribed sphere
    /// is inside needs no vertex test.
    pub fn outside(&self, lib: &[Solid], s: usize, x: &Xf) -> bool {
        let c = x.t;
        let (inr, rad) = (lib[s].inr, lib[s].radius);
        let d = norm(c);
        if d + inr > self.rc + 1e-6 { return true; }
        if d + rad <= self.rin + 1e-6 { return false; }
        let mut m = f64::MIN;
        for (n, k) in &self.planes { let h = dot(*n, c) - k; if h > m { m = h; } }
        if m + inr > 1e-6 { return true; }
        if m + rad <= 1e-6 { return false; }
        // only the planes the circumscribed sphere crosses; their normals go into the solid's frame
        let rt = mt(&x.r);
        for (n, k) in &self.planes {
            let h = dot(*n, c) - k;
            if h + rad <= 1e-6 { continue; }
            let nl = mv(&rt, *n);
            for p in &lib[s].v { if dot(nl, *p) + h > 1e-6 { return true; } }
        }
        false
    }

    /// Which vertex orbits of the hull the piece touches, as a bitmask (orbits beyond 64 share bits).
    pub fn cover(&self, lib: &[Solid], s: usize, x: &Xf) -> u64 {
        let mut m = 0u64;
        // only a piece that reaches the inscribed sphere's outside can touch a hull vertex
        if norm(x.t) + lib[s].radius < self.rin - 1e-6 { return 0; }
        for p in &lib[s].v {
            let q = x.ap(*p);
            let r2 = dot(q, q);
            for (oi, (o2, vs)) in self.orb.iter().enumerate() {
                if (r2 - o2).abs() > 1e-4 { continue; }
                if vs.iter().any(|h| dist(*h, q) < 1e-6) { m |= 1 << (oi & 63); }
            }
        }
        m
    }

    /// All orbits, as `cover` counts them.
    pub fn all(&self) -> u64 { let mut m = 0u64; for oi in 0..self.orb.len() { m |= 1 << (oi & 63); } m }

    /// Inscribed spheres, the rule of `validate::orbit`: true if the piece (centre `c`, inradius
    /// `il`) overlaps an image of itself or of a chain piece under a rotation other than the identity.
    pub fn orbit_overlap(&self, lib: &[Solid], c: V3, il: f64, pieces: &[(usize, Xf)]) -> bool {
        let rs = 2.0 * il - 1e-4;
        for g in &self.grp[1..] {
            let gc = mv(&g.r, c);
            let d = sub(gc, c);
            let d2 = dot(d, d);
            if d2 > 1e-10 && d2 < rs * rs { return true; }
            for &(s, x) in pieces {
                let r = il + lib[s].inr - 1e-4;
                let d = sub(gc, x.t);
                let d2 = dot(d, d);
                if d2 > 1e-10 && d2 < r * r { return true; }
            }
        }
        false
    }

    /// The group axis line with direction `w` (either sense), if any: its order.
    pub fn axis_order(&self, w: V3) -> Option<usize> {
        for (a, o) in &self.axes { let c = cross(*a, w); if dot(c, c) < 1e-12 { return Some(*o); } }
        None
    }

    /// Every way the solid can sit with its axis `u` on a group axis of order `p` and touch the
    /// hull: it lies inside the hull and one of its vertices off the axis is a hull vertex. (An
    /// edge of the solid that is a hull edge has such a vertex at one end, so that case is
    /// included.) Poses that a rotation of the group and a symmetry of the solid carry into one
    /// another are listed once. Returns the placements of the solid.
    pub fn poses(&self, lib: &[Solid], s: usize, u: V3, p: usize) -> Vec<Xf> {
        let sl = &lib[s];
        let mut out: Vec<Xf> = Vec::new();
        let a0 = match self.axes.iter().find(|x| x.1 == p) { Some(x) => x.0, None => return out };
        let perp = |d: V3| -> (V3, V3) { let t = if d[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }; let e1 = unit(cross(d, t)); (e1, cross(d, e1)) };
        let (e1, e2) = perp(u);
        for sg in [1.0, -1.0] {
            let a = scale(a0, sg);
            let (f1, f2) = perp(a);
            // any rotation that takes u to a; the roll about a comes from the vertex match
            let r0 = mmul(&from_cols(f1, f2, a), &mt(&from_cols(e1, e2, u)));
            for vp in &sl.v {
                let zv = dot(*vp, u);
                let pv = mv(&r0, sub(*vp, scale(u, zv)));
                let rho = norm(pv);
                if rho < 1e-6 { continue; }
                for h in &self.v {
                    let zh = dot(*h, a);
                    let ph = sub(*h, scale(a, zh));
                    if (norm(ph) - rho).abs() > 1e-6 { continue; }
                    let th = dot(cross(pv, ph), a).atan2(dot(pv, ph));
                    let x = Xf { r: mmul(&rot(a, th), &r0), t: scale(a, zh - zv) };
                    if norm(x.t) < 1e-6 { continue; }
                    if dist(x.ap(*vp), *h) > 1e-6 { continue; }
                    if sl.v.iter().any(|q| { let w = x.ap(*q); self.planes.iter().any(|(n, k)| dot(*n, w) - k > 1e-6) }) { continue; }
                    // the same placed solid, up to the group
                    let dup = out.iter().any(|y| self.grp.iter().any(|g| dist(mv(&g.r, x.t), y.t) < 1e-6 && { let rel = mmul(&mt(&y.r), &mmul(&g.r, &x.r)); sl.syms.iter().any(|m| mclose(m, &rel, 1e-6)) }));
                    if !dup { out.push(x); }
                }
            }
        }
        out
    }
}
