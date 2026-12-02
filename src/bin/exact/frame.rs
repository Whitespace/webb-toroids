//! The fixed icosahedral frame: the 60 rotations as exact matrices, the 31 axis lines, the star
//! of 61 lines (2-, 3-, 5-fold axes and the 30 green lines) as exact unit vectors, and the
//! joints: every regular polygon all of whose edges run along star lines.
use crate::field::*;
use crate::geom::*;
use std::collections::HashMap;

pub struct Line {
    pub order: usize,
    /// direction, not normalised, coordinates in Q(phi)
    pub u: V3K,
    pub uu: K,
    pub uf: V3,
    /// a rotation of the group about this line that generates the line's cyclic group
    pub rot: usize,
}

pub struct Port {
    pub k: usize,
    /// edge vectors in order, counter-clockwise seen from the side the normal points to,
    /// starting at the least edge vector; vertex 0 is the start of e[0]
    pub e: Vec<V3K>,
    pub ef: Vec<V3>,
    pub nf: V3,
    /// vertices relative to vertex 0, and the centre
    pub pf: Vec<V3>,
    pub cf: V3,
}

pub struct Frame {
    pub g: Vec<M3K>,
    pub gf: Vec<M3>,
    pub lines: Vec<Line>,
    pub star: Vec<V3K>,
    pub starf: Vec<V3>,
    pub star_ix: HashMap<V3K, u16>,
    pub ports: Vec<Port>,
    pub port_ix: HashMap<(u8, V3K, V3K), u32>,
    /// gen60[a][b]: the rotations about lines a and b generate the whole group
    pub gen60: Vec<Vec<bool>>,
    /// 2 cos(2 pi / k) and 1 / sin(2 pi / k) for the polygon sizes in use
    pub two_cos: [Option<K>; 11],
    pub csc: [Option<K>; 11],
}

pub const SIZES: [usize; 6] = [3, 4, 5, 6, 8, 10];

fn kv(a: [K; 3]) -> V3K { a }

impl Frame {
    pub fn new() -> Frame {
        let (o, l, phi) = (K::ZERO, K::ONE, K::zphi(0, 1));
        // 120 degrees about (1, 1, 1)
        let g3: M3K = [[o, o, l], [l, o, o], [o, l, o]];
        // 72 degrees about u = (0, 1, phi): cos = (phi - 1) / 2, sin = r / 2, |u| = r
        let u = kv([o, l, phi]);
        let c = K::qphi(-1, 1, 2);
        let half = K::qphi(1, 0, 2);
        let k1 = l.sub(&c).mul(&K::zphi(2, 1).inv());
        let ux: M3K = [[o, u[2].neg(), u[1]], [u[2], o, u[0].neg()], [u[1].neg(), u[0], o]];
        let mut g5 = [[o; 3]; 3];
        for i in 0..3 { for j in 0..3 {
            let mut x = ux[i][j].mul(&half).add(&u[i].mul(&u[j]).mul(&k1));
            if i == j { x = x.add(&c); }
            g5[i][j] = x;
        } }
        let chk = rot(unit([0.0, 1.0, (1.0 + 5f64.sqrt()) / 2.0]), 0.4 * std::f64::consts::PI);
        assert!(mclose(&mf(&g5), &chk, 1e-12), "exact 5-fold generator does not match");
        let mut g: Vec<M3K> = vec![MIDENT];
        let mut i = 0;
        while i < g.len() {
            for gen in [&g5, &g3] {
                let n = mmulk(gen, &g[i]);
                if !g.contains(&n) { g.push(n); }
            }
            i += 1;
            assert!(g.len() <= 60);
        }
        assert_eq!(g.len(), 60);
        let gf: Vec<M3> = g.iter().map(mf).collect();

        // exact direction vectors of the axes: orbits of three seeds
        let orbit = |seed: &V3K| -> Vec<V3K> {
            let mut out: Vec<V3K> = Vec::new();
            for m in &g { for s in [false, true] {
                let mut v = mvk(m, seed);
                if s { v = vneg(&v); }
                if !out.contains(&v) { out.push(v); }
            } }
            out
        };
        let dirs: Vec<V3K> = [kv([l, o, o]), kv([l, l, l]), kv([o, l, phi])].iter().flat_map(|s| orbit(s)).collect();
        let mut lines: Vec<Line> = Vec::new();
        for (gi, m) in gf.iter().enumerate().skip(1) {
            let a = rot_axis(m);
            if lines.iter().any(|ln| dot(ln.uf, a).abs() > 1.0 - 1e-9) { continue; }
            let tr = m[0][0] + m[1][1] + m[2][2];
            let order = if (tr + 1.0).abs() < 1e-9 { 2 } else if tr.abs() < 1e-9 { 3 } else { 5 };
            let u = *dirs.iter().find(|d| dist(unit(vf(d)), a) < 1e-9).expect("axis direction not in the exact list");
            lines.push(Line { order, uu: vdot(&u, &u), u, uf: a, rot: gi });
        }
        assert_eq!(lines.len(), 31);
        lines.sort_by_key(|ln| std::cmp::Reverse(ln.order));
        for ln in &lines { assert!(vsub(&mvk(&g[ln.rot], &ln.u), &ln.u).iter().all(|x| x.is_zero())); }

        // the star as exact unit vectors
        let mut star: Vec<V3K> = Vec::new();
        star.extend(orbit(&kv([l, o, o])));
        star.extend(orbit(&vscale(&kv([o, l, phi]), &K::r().inv())));
        star.extend(orbit(&vscale(&kv([l, l, l]), &K::t().inv())));
        star.extend(orbit(&vscale(&kv([l, l, o]), &K::w().inv())));
        assert_eq!(star.len(), 122);
        for s in &star { assert_eq!(vdot(s, s), K::ONE); }
        let starf: Vec<V3> = star.iter().map(vf).collect();
        let star_ix: HashMap<V3K, u16> = star.iter().enumerate().map(|(i, v)| (*v, i as u16)).collect();

        let mut two_cos: [Option<K>; 11] = [None; 11];
        let mut csc: [Option<K>; 11] = [None; 11];
        let two = K::int(2);
        two_cos[3] = Some(K::int(-1)); csc[3] = Some(two.mul(&K::t().inv()));
        two_cos[4] = Some(o); csc[4] = Some(l);
        two_cos[5] = Some(K::zphi(-1, 1)); csc[5] = Some(two.mul(&K::r().inv()));
        two_cos[6] = Some(l); csc[6] = Some(two.mul(&K::t().inv()));
        two_cos[8] = Some(K::w()); csc[8] = Some(K::w());
        two_cos[10] = Some(phi); csc[10] = Some(two.mul(&K::r()).mul(&K::zphi(-1, 2).inv()));
        for k in SIZES {
            let a = 2.0 * std::f64::consts::PI / k as f64;
            assert!((two_cos[k].unwrap().to_f64() - 2.0 * a.cos()).abs() < 1e-12);
            assert!((csc[k].unwrap().to_f64() - 1.0 / a.sin()).abs() < 1e-12);
        }

        // joints: regular polygons with every edge on a star line
        let mut ports: Vec<Port> = Vec::new();
        let mut port_ix: HashMap<(u8, V3K, V3K), u32> = HashMap::new();
        for k in SIZES {
            let tc = two_cos[k].unwrap();
            let cosk = tc.div_int(2);
            for e0 in &star { for e1 in &star {
                if vdot(e0, e1) != cosk { continue; }
                let mut e = vec![*e0, *e1];
                let mut ok = true;
                for i in 2..k {
                    let nx = vsub(&vscale(&e[i - 1], &tc), &e[i - 2]);
                    if !star_ix.contains_key(&nx) { ok = false; break; }
                    e.push(nx);
                }
                if !ok || e.iter().min().unwrap() != e0 { continue; }
                assert_eq!(vsub(&vscale(&e[k - 1], &tc), &e[k - 2]), e[0]);
                let ef: Vec<V3> = e.iter().map(vf).collect();
                let nf = unit(cross(ef[0], ef[1]));
                let mut pf = vec![[0.0; 3]];
                for i in 0..k - 1 { let p = add(pf[i], ef[i]); pf.push(p); }
                let mut cf = [0.0; 3];
                for p in &pf { cf = add(cf, *p); }
                cf = scale(cf, 1.0 / k as f64);
                port_ix.insert((k as u8, e[0], e[1]), ports.len() as u32);
                ports.push(Port { k, e, ef, nf, pf, cf });
            } }
        }

        let o0 = [0.0; 3];
        let gen60: Vec<Vec<bool>> = (0..31).map(|a| (0..31).map(|b| {
            a != b && closure(&[Xf { r: gf[lines[a].rot], t: o0 }, Xf { r: gf[lines[b].rot], t: o0 }], 60).map_or(false, |c| c.len() == 60)
        }).collect()).collect();
        Frame { g, gf, lines, star, starf, star_ix, ports, port_ix, gen60, two_cos, csc }
    }

    /// The joint a placed face is, if it is one: `e` are its edge vectors in order, counter-
    /// clockwise seen from outside. Returns the joint and which of the face's vertices is the
    /// joint's vertex 0.
    pub fn port_of(&self, e: &[V3K]) -> Option<(u32, usize)> {
        let k = e.len();
        let mut j = 0;
        for i in 1..k { if e[i] < e[j] { j = i; } }
        self.port_ix.get(&(k as u8, e[j], e[(j + 1) % k])).map(|p| (*p, j))
    }

    pub fn line_of(&self, d: V3) -> Option<usize> { self.lines.iter().position(|ln| dot(ln.uf, d).abs() > 1.0 - 1e-9) }
}
