//! Centre filter: hits that inscribed spheres condemn, decided on a few scalars.
//!
//! A hit fixes the group: for a 60-element recipe it is the icosahedral rotation group with
//! centre C = s u on the seed axis, a p-fold axis along the seed axis u and a q-fold axis along
//! the end piece's axis w through C. `validate::orbit` rejects the candidate if, for a group
//! element g other than the identity and chain pieces i, j (centres c, inscribed radii inr),
//!
//!     LO < |g c_i - c_j| < inr_i + inr_j - TOL          (the rule; LO = 1e-5, TOL = 1e-4)
//!
//! Most hits fail it for a reason that takes a few scalars to see: a piece too close to C for
//! its size meets one of its own 59 images, or a copy of the seed or of the end piece. The tests
//! below name such a pair without building the group:
//!
//!   T2  the end piece and its own image on the next q-fold axis          `end_self`
//!   T3  a link and one of its own images
//!         whatever the roll of the group about u, or about w (a table)   `link`
//!         for the group as it is (all 31 axes)                           `link_exact`, X_OWN
//!   T4  the end piece and a copy of the seed                             `end_seed`
//!   T5  a link and a copy of the seed                                    `link_exact`, X_SEED
//!   T6  a link and a copy of the end piece                               `link_exact`, X_END
//!
//! They reason about the exact group G0: centre C, a p-fold axis exactly along u, a q-fold axis
//! w0 in the half-plane of u and w, at exactly the group's angle from u. A test fires only when
//! G0 has a g other than the identity and pieces i, j with
//!
//!     LO + m < |g c_i - c_j| < inr_i + inr_j - TOL - m,    m = margin(r_i, r_j) = 2e-5 (1 + r_i + r_j),
//!
//! r being the distance of a piece from C. The margin pays for what the reference may see
//! differently:
//!   - 1e-5 of room, asked for outright;
//!   - the generators: `entry` takes an end axis whose cos to the seed axis is within 1e-7 of
//!     the group's, so w is within e = 2.9e-7 rad of w0 (the smallest angle between two axes of
//!     the group is 20.9 degrees, its sin 0.3568). The reference's elements are words in the
//!     rotations about u and about w (`from_recipe`). Turning the axis of a rotation by e moves
//!     the image of a point at distance r from C by at most 2 e r, and no word has more than 7
//!     rotations about the end axis (`Tabs::build` checks the recipes), so the image of piece i
//!     moves by at most 4.1e-6 r_i. (Or r_j: |g c_i - c_j| = |c_i - g' c_j|, g' the inverse.)
//!   - the group cache: the reference may test with the group of an earlier hit that has the
//!     same cache key, so a centre within 1e-6 along the seed axis and a roll about it within
//!     1e-6 rad. That is the same group moved by a screw T about the seed axis, and
//!     |T g T' c_i - c_j| = |g T' c_i - T' c_j|, so the distance moves by at most
//!     2e-6 + 1e-6 (rho_i + rho_j), rho <= r the distance of a piece from the seed axis;
//!   - where the end piece is: the two axis lines are coplanar to 1e-7, so its centre is within
//!     2.9e-7 of the line through C along w, and within 5.7e-7 + 2.9e-7 db of the point at
//!     distance db on w0 where the tests take it to be (twice that in T2, which moves it too).
//!     The seed's centre is on the seed axis exactly;
//!   - rounding in the tests themselves: below 1e-9 (1 + r).
//! Together under 1.4e-5 + 6.7e-6 r_i + 1.3e-6 r_j, against 2e-5 (1 + r_i + r_j). (The solids are
//! given to 16 digits, so the errors really met are near 1e-13; CENTRE_CHECK prints them.)
//!
//! So a candidate a test condemns is rejected by the reference through inscribed spheres whoever
//! filled the cache entry it uses: it ends as prefix-overlap, prefix-q, overlap-quick,
//! overlap-centre or overlap-sphere, never further down. Where both pieces of the pair belong to
//! the prefix the group cache judges, every hit with that cache key ends as prefix-overlap.
use crate::geom::*;

pub const LO: f64 = 1e-5;
pub const TOL: f64 = 1e-4;
#[inline(always)]
pub fn margin(ri: f64, rj: f64) -> f64 { 2e-5 * (1.0 + ri + rj) }

/// Cells of a D table, equal steps in cos^2 of the polar angle.
const NC: usize = 2048;
/// Step of the sample grid behind a D table, in polar angle and (at most) in azimuth: 0.1 degree.
const STEP: f64 = std::f64::consts::PI / 1800.0;
/// The D tables are not used for a link closer than this to the centre.
const RMIN: f64 = 0.05;
/// Half-width, in polar angle, of the window about each group axis in which a D table holds the
/// on-axis bound, and what is added to that bound (see `Tabs::link`).
const WIN: f64 = 1e-3;
const WPAD: f64 = 2e-3;

/// Bits of `Tabs::link`: which axis and which form of T3 fired.
pub const L_UTAB: u8 = 1;
pub const L_UROT: u8 = 2;
pub const L_WTAB: u8 = 4;
pub const L_WROT: u8 = 8;

/// Bits of `Tabs::link_exact`: the link against one of its own images (T3), a copy of the seed
/// (T5), a copy of the end piece (T6).
pub const X_OWN: u8 = 1;
pub const X_SEED: u8 = 2;
pub const X_END: u8 = 4;

/// Slots of an axis list: the 31 axes of the group and one that is empty, so that the list is
/// whole blocks for the vector loop of `link_exact`.
const NA: usize = 32;
const NW: usize = 8;
/// Added to a squared distance to take an axis of the wrong order out of a test.
const OFF: f64 = 1e300;

/// The 31 axes of the group one recipe generates, as unit directions in the frame of its two
/// generator axes (`Frame`): x along e2, y along e3, z along the first generator's axis.
pub struct Axes {
    x: [f64; NA],
    y: [f64; NA],
    z: [f64; NA],
    /// (2 sin(pi/order))^2: times the squared distance of a point from the axis this is the
    /// squared distance from the point to its image under the smallest turn about the axis
    k2: [f64; NA],
    /// 0 for an axis of the first generator's order (p), else OFF; the same for the second (q)
    np: [f64; NA],
    nq: [f64; NA],
}

impl Axes {
    /// The recipe (p, q, c, rec) worked out in its own frame, as `build_tables` does for the
    /// group cache key: first generator axis z, the second in the x-z plane at cos c from it.
    fn of(p: usize, q: usize, c: f64, rec: &[(usize, usize)]) -> Axes {
        let el = Axes::elements(p, q, c, rec);
        let axs = group_axes(&el.iter().map(|x| x.r).collect::<Vec<M3>>());
        let count = |n: usize| axs.iter().filter(|x| x.1 == n).count();
        assert!(axs.len() == 31 && count(2) == 15 && count(3) == 10 && count(5) == 6, "centre filter: a 60-element recipe that is not the icosahedral group");
        let w0 = [(1.0 - c * c).sqrt(), 0.0, c];
        assert!(axs.iter().any(|x| x.1 == p && x.0[2].abs() > 1.0 - 1e-9) && axs.iter().any(|x| x.1 == q && dot(x.0, w0).abs() > 1.0 - 1e-9), "centre filter: a generator axis of a recipe is not an axis of that order");
        let mut a = Axes { x: [0.0; NA], y: [0.0; NA], z: [0.0; NA], k2: [0.0; NA], np: [OFF; NA], nq: [OFF; NA] };
        for (k, &(d, o)) in axs.iter().enumerate() {
            a.x[k] = d[0];
            a.y[k] = d[1];
            a.z[k] = d[2];
            a.k2[k] = (2.0 * (std::f64::consts::PI / o as f64).sin()).powi(2);
            if o == p { a.np[k] = 0.0; }
            if o == q { a.nq[k] = 0.0; }
        }
        a
    }
    /// The 60 elements of the recipe in its own frame, about the origin.
    fn elements(p: usize, q: usize, c: f64, rec: &[(usize, usize)]) -> Vec<Xf> {
        let tau = 2.0 * std::f64::consts::PI;
        let gens = [Xf::about([0.0; 3], [0.0, 0.0, 1.0], tau / p as f64), Xf::about([0.0; 3], [(1.0 - c * c).sqrt(), 0.0, c], tau / q as f64)];
        let mut el = Vec::new();
        from_recipe(&gens, rec, &mut el);
        el
    }
}

/// The frame of a hit's two axes, in which `Axes` are given: e2 in the plane of the seed axis u
/// and the end axis w, at right angles to u on the side of w; e3 = u x e2. It is the frame the
/// group cache key is taken in (`group_key`), so the axes are those of G0 (module text).
#[derive(Clone, Copy)]
pub struct Frame { pub e2: V3, pub e3: V3, pub u: V3 }
impl Frame {
    #[inline]
    pub fn new(u: V3, w: V3) -> Frame {
        let e2 = unit(sub(w, scale(u, dot(u, w))));
        Frame { e2, e3: cross(u, e2), u }
    }
}

/// Constants of the icosahedral rotation group, indexed by axis order (2, 3, 5).
pub struct Tabs {
    /// `dsq[n][k]`: for unit vectors x whose polar angle b from an n-fold axis has
    /// k / NC <= cos^2 b <= (k + 1) / NC, an upper bound on the square of the distance from x to
    /// its nearest image other than itself (see `link`)
    dsq: [Vec<f32>; 6],
    /// (2 sin(pi/n))^2: a point at distance 1 from an n-fold axis and its image under the rotation by 2 pi / n
    rot2: [f64; 6],
    /// distance between a unit point on an n-fold axis and its nearest image: 0.6180, 0.7136, 1.0515
    hop: [f64; 6],
    /// `kc[p][q]`: the cos between one q-fold axis direction and every p-fold axis direction, both
    /// senses of each, largest first
    kc: [[Vec<f64>; 6]; 6],
    /// per recipe of the search (same numbering), the axes of its group; None unless it has 60 elements
    ax: Vec<Option<Box<Axes>>>,
}

/// The icosahedral rotation group about the origin, and its 31 axes with their orders.
fn icosa() -> (Vec<Xf>, Vec<(V3, usize)>) {
    let phi = (1.0 + 5f64.sqrt()) / 2.0;
    let tau = 2.0 * std::f64::consts::PI;
    let g = closure(&[Xf::about([0.0; 3], unit([0.0, 1.0, phi]), tau / 5.0), Xf::about([0.0; 3], unit([1.0, 1.0, 1.0]), tau / 3.0)], 60).unwrap();
    let axs = group_axes(&g.iter().map(|x| x.r).collect::<Vec<M3>>());
    assert!(g.len() == 60 && axs.len() == 31);
    (g, axs)
}

impl Tabs {
    /// `pq`: the group recipes of the search (first axis order, second, cos between them, recipe).
    pub fn build(pq: &[(usize, usize, f64, Vec<(usize, usize)>)]) -> Tabs {
        // the margin counts on this (module text): no group element needs more than 7 rotations about the end axis
        for x in pq.iter().filter(|x| x.3.len() == 60) {
            let mut n1 = vec![0u32; 60];
            for k in 1..60 { n1[k] = n1[x.3[k].1] + (x.3[k].0 == 1) as u32; }
            assert!(n1.iter().all(|n| *n <= 7), "centre filter: a group recipe with more than 7 rotations about the end axis");
        }
        let (pi, tau) = (std::f64::consts::PI, 2.0 * std::f64::consts::PI);
        let (_, axs) = icosa();
        let ax = pq.iter().map(|x| if x.3.len() == 60 { Some(Box::new(Axes::of(x.0, x.1, x.2, &x.3))) } else { None }).collect();
        let mut t = Tabs { dsq: Default::default(), rot2: [0.0; 6], hop: [0.0; 6], kc: Default::default(), ax };
        for &(a, oa) in &axs {
            for &(b, ob) in &axs {
                let c = dot(a, b).abs();
                // nearest other axis of the same order: the group carries a point on one axis to every axis of that order
                if oa == ob && c < 1.0 - 1e-9 { t.hop[oa] = if t.hop[oa] == 0.0 { (2.0 - 2.0 * c).sqrt() } else { t.hop[oa].min((2.0 - 2.0 * c).sqrt()) }; }
            }
        }
        for n in [2usize, 3, 5] { t.rot2[n] = (2.0 * (pi / n as f64).sin()).powi(2); }
        for q in [2usize, 3, 5] {
            let a = axs.iter().find(|x| x.1 == q).unwrap().0;
            for p in [3usize, 5] {
                let v = &mut t.kc[p][q];
                for &(b, ob) in &axs { if ob == p { for c in [dot(a, b), -dot(a, b)] { if !v.iter().any(|x: &f64| (x - c).abs() < 1e-9) { v.push(c); } } } }
                v.sort_by(|x, y| y.partial_cmp(x).unwrap());
            }
        }
        // D tables. f(x) = distance from the unit vector x to its nearest image under the 59
        // rotations: the least, over the 31 axes, of 2 sin(pi/order) times the distance of x from
        // the axis (larger turns about the same axis carry x further). f is 2-Lipschitz in x.
        // D_n(b) = the largest f at polar angle b from an n-fold axis. f is sampled on a grid of
        // step STEP in b and at most STEP in azimuth over one period: every x is within STEP of a
        // sample at the nearest grid value of b, so f(x) <= that sample + 2 STEP.
        for n in [2usize, 3, 5] {
            let base = axs.iter().find(|x| x.1 == n).unwrap().0;
            let ex = unit(cross(base, if base[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
            let ey = cross(base, ex);
            let comp: Vec<[f64; 4]> = axs.iter().map(|&(a, o)| [dot(a, ex), dot(a, ey), dot(a, base), (2.0 * (pi / o as f64).sin()).powi(2)]).collect();
            let nb = (pi / 2.0 / STEP).ceil() as usize;
            let hb = pi / 2.0 / nb as f64;
            let nphi = (tau / n as f64 / hb).ceil() as usize;
            let az: Vec<(f64, f64)> = (0..nphi).map(|j| (j as f64 * tau / n as f64 / nphi as f64).sin_cos()).collect();
            let mut dmax = vec![0.0f64; nb + 1];
            for i in 0..=nb {
                let (sb, cb) = (i as f64 * hb).sin_cos();
                let mut best = 0.0f64;
                for &(sp, cp) in &az {
                    let (x, y) = (sb * cp, sb * sp);
                    let mut m = f64::MAX;
                    for c in &comp { let d = x * c[0] + y * c[1] + cb * c[2]; let f = c[3] * (1.0 - d * d); if f < m { m = f; } }
                    if m > best { best = m; }
                }
                dmax[i] = best.max(0.0).sqrt();
            }
            // the largest value anywhere is the edge of the snub dodecahedron of circumradius 1
            let top = dmax.iter().cloned().fold(0.0, f64::max);
            assert!(top < 0.463_857 && top > 0.4600, "centre filter: D table for order {} tops at {}", n, top);
            let cells: Vec<f64> = (0..NC).map(|k| {
                // polar angles of the cell, its cos^2 range widened against rounding where the index is taken
                let (t0, t1) = ((k as f64 / NC as f64 - 1e-9).max(0.0), ((k + 1) as f64 / NC as f64 + 1e-9).min(1.0));
                let (b0, b1) = (t1.sqrt().acos(), t0.sqrt().acos());
                // Every angle of the cell has its nearest grid value in i0..=i1. One more either
                // side: the cell is taken at the angle from w, the bound is needed at the angle
                // from w0, 2.9e-7 away at most.
                let (i0, i1) = (((b0 / hb).floor() as usize).saturating_sub(1), ((b1 / hb).ceil() as usize + 1).min(nb));
                let mut d = dmax[i0..=i1].iter().cloned().fold(0.0, f64::max) + 2.0 * hb;
                // near the polar angle of a group axis x may lie on that axis: see `link`
                for &(a, o) in &axs {
                    let th = dot(a, base).abs().min(1.0).acos();
                    if th + WIN >= b0 && th - WIN <= b1 { d = d.max(t.hop[o] + WPAD); }
                }
                d
            }).collect();
            // rounded up: single precision is 6e-8 off at most
            t.dsq[n] = cells.iter().map(|d| (d * d * (1.0 + 1e-6)) as f32).collect();
        }
        t
    }

    /// T2, the end piece against its own image. It sits on a q-fold axis at distance `db` from
    /// the centre; the group carries it to the neighbouring q-fold axis, `hop[q] * db` away, by
    /// an element that is not the identity because the two places differ.
    #[inline]
    pub fn end_self(&self, db: f64, inr: f64, q: usize) -> bool {
        let (d, m) = (self.hop[q] * db, margin(db, db));
        d > LO + m && d < 2.0 * inr - TOL - m
    }

    /// T4, the end piece against the copies of the seed. The seed sits at distance |s| from the
    /// centre on a p-fold axis, and the group carries it to every p-fold axis in both senses.
    /// The end piece is at distance `db` on a q-fold axis, so the copies are at
    /// sqrt(s^2 + db^2 - 2 |s| db c) from it, c over `kc[p][q]`. Each of them is the seed's image
    /// under some g other than the identity: for the seed itself take a rotation about the seed
    /// axis, which leaves its centre where it is. Nearest copy first; one within LO of the end
    /// piece is the same place and is passed over, as the rule passes over it.
    #[inline]
    pub fn end_seed(&self, s: f64, db: f64, inr_a: f64, inr_b: f64, p: usize, q: usize) -> bool {
        let s = s.abs();
        let m = margin(s, db);
        let (lo, hi) = (LO + m, inr_a + inr_b - TOL - m);
        if hi <= lo { return false; }
        for &c in &self.kc[p][q] {
            let d2 = s * s + db * db - 2.0 * s * db * c;
            if d2 >= hi * hi { return false; }
            if d2 > lo * lo { return true; }
        }
        false
    }

    /// T3 without the roll, a link against its own images. `v` = the link's centre minus the
    /// group centre, r = |v|, `u` and `w` the unit directions of the p-fold (seed) and q-fold
    /// (end piece) axes through the centre. Returns the L_ bits of what fired, 0 if nothing. With
    /// lo = LO + m and hi = 2 inr - TOL - m, m = margin(r, r), the link is condemned once some g
    /// other than the identity is shown to have lo < |g c - c| < hi. Per axis a of order n, two ways:
    ///
    /// Rotation: g = the turn by 2 pi / n about a. |g c - c| = 2 sin(pi/n) rho exactly, rho the
    /// distance of the link from the axis; both ends are tested.
    ///
    /// Table: r^2 dsq[n][cell] < hi^2, the cell taken at cos^2 of the polar angle b of v from a
    /// (b and pi - b give the same: a 2-fold axis perpendicular to a swaps them). Whatever the
    /// roll of the group about a, either
    ///  (i) the link is further than eta = 2.6e-5 + 3.5e-5 r from every axis of the group. Then
    ///      every image is at least 2 sin(pi/5) eta = 1.1756 eta >= lo away, and the nearest is at
    ///      most r D_n(b) away, which the cell bounds: the largest sample of the cell's angles
    ///      plus 2 STEP (see `build`);
    ///  (ii) or it is within eta of an axis A of order k. Its images under the turns about A may
    ///      then be closer than LO, which the rule lets pass (a piece on an axis is its own
    ///      image), so they prove nothing. Take instead a g that carries A to the nearest other
    ///      k-fold axis. The foot of the link on A is between r - eta and r from the centre and
    ///      moves by hop[k] times that, so |g c - c| is between hop[k] (r - eta) - 2 eta and
    ///      hop[k] r + 2 eta. The first is above lo for r >= RMIN (0.0308 against 3.2e-5 at
    ///      r = RMIN, and it grows faster). For the second: b is within asin(eta / r) <= 5.6e-4
    ///      < WIN of the polar angle of A, every cell that reaches into that window holds at
    ///      least hop[k] + WPAD, and r WPAD >= 2 eta for r >= RMIN.
    /// In both cases g is not the identity and the pair is inside the rule with the margin.
    /// (For a = w the cell is taken at the angle from w, not from w0: `build` allows for it.)
    #[inline]
    pub fn link(&self, v: V3, inr: f64, u: V3, p: usize, w: V3, q: usize) -> u8 {
        let r2 = dot(v, v);
        let r = r2.sqrt();
        let m = margin(r, r);
        let (lo, hi) = (LO + m, 2.0 * inr - TOL - m);
        if hi <= lo { return 0; }
        let (lo2, hi2) = (lo * lo, hi * hi);
        let k = if r >= RMIN { NC as f64 / r2 } else { -1.0 };
        let mut why = 0;
        for (a, n, tab, rot) in [(u, p, L_UTAB, L_UROT), (w, q, L_WTAB, L_WROT)] {
            let h = dot(v, a);
            let d2 = self.rot2[n] * (r2 - h * h);
            if d2 > lo2 && d2 < hi2 { why |= rot; }
            if k > 0.0 && r2 * (self.dsq[n][((h * h * k) as usize).min(NC - 1)] as f64) < hi2 { why |= tab; }
        }
        why
    }

    /// The tests that know the roll: a link against its own images (T3), the copies of the seed
    /// (T5) and the copies of the end piece (T6), on the 31 axes of the group as it lies. `ri` is
    /// the recipe, `f` the frame of the hit's two axes, `v` = the link's centre minus the group
    /// centre, r = |v|; the seed (inscribed radius `inr_a`) is at distance |s| from the centre on
    /// the first generator's axis, the end piece (`inr_b`) at distance `db` on the second's.
    /// Returns the X_ bits. For an axis A (unit direction, order n) let h = v . A.
    ///
    /// T3: the turn by 2 pi / n about A carries the link's centre c to a point at distance
    /// 2 sin(pi/n) sqrt(r^2 - h^2) from c. It is not the identity. A link on an axis is its own
    /// image there and the lower end of the window passes over it, as the rule does.
    ///
    /// T5: the group carries the seed's centre to the points at distance |s| on every p-fold
    /// axis, in both senses; they are at sqrt(r^2 + s^2 -+ 2 s h) from c, over the axes of order
    /// p. The element is not the identity, or the copy is the seed itself: then take the turn
    /// about the seed axis, which leaves the seed's centre where it is.
    ///
    /// T6: the same for the end piece, at distance `db` on every q-fold axis:
    /// sqrt(r^2 + db^2 -+ 2 db h) over the axes of order q; for the end piece itself the turn
    /// about its own axis.
    ///
    /// Each window is (LO + m, inr_i + inr_j - TOL - m) with m the margin of that pair, compared
    /// on the squares. All 32 slots go through the same arithmetic: the empty slot has k2 = 0,
    /// and OFF takes an axis of another order out of T5 and T6.
    #[inline]
    pub fn link_exact(&self, ri: usize, f: &Frame, v: V3, inr: f64, s: f64, inr_a: f64, db: f64, inr_b: f64) -> u8 {
        let a = match &self.ax[ri] { Some(a) => a, None => return 0 };
        let (x, y, z) = (dot(v, f.e2), dot(v, f.e3), dot(v, f.u));
        let r2 = x * x + y * y + z * z;
        let r = r2.sqrt();
        // (lo^2, hi^2) of a pair; an empty window where the two bounds have crossed
        let win = |m: f64, top: f64| { let (lo, hi) = (LO + m, top - TOL - m); if hi > lo { (lo * lo, hi * hi) } else { (1.0, 0.0) } };
        let (ol, oh) = win(margin(r, r), 2.0 * inr);
        let (sl, sh) = win(margin(s.abs(), r), inr_a + inr);
        let (el, eh) = win(margin(db, r), inr_b + inr);
        let (bs, be, s2, d2) = (r2 + s * s, r2 + db * db, 2.0 * s, 2.0 * db);
        let mut why = 0u8;
        for c in 0..NA / NW {
            let mut m = [0u8; NW];
            for l in 0..NW {
                let k = c * NW + l;
                let h = x * a.x[k] + y * a.y[k] + z * a.z[k];
                let t = a.k2[k] * (r2 - h * h);
                let own = (t > ol) & (t < oh);
                let (gs, ge) = (s2 * h, d2 * h);
                let (s0, s1) = (bs - gs + a.np[k], bs + gs + a.np[k]);
                let seed = ((s0 > sl) & (s0 < sh)) | ((s1 > sl) & (s1 < sh));
                let (e0, e1) = (be - ge + a.nq[k], be + ge + a.nq[k]);
                let end = ((e0 > el) & (e0 < eh)) | ((e1 > el) & (e1 < eh));
                m[l] = own as u8 * X_OWN | seed as u8 * X_SEED | end as u8 * X_END;
            }
            for l in 0..NW { why |= m[l]; }
        }
        why
    }

    /// CENTRE_CHECK: the tables against the group itself, element by element, on points drawn
    /// with a fixed sequence. `pq` as for `build`. Returns the lines to print and whether all held.
    pub fn selftest(&self, pq: &[(usize, usize, f64, Vec<(usize, usize)>)]) -> (Vec<String>, bool) {
        let mut seed = 0x9E37_79B9_7F4A_7C15u64;
        let mut rnd = move || { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((seed >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0 };
        let mut dir = move || loop { let x = [rnd(), rnd(), rnd()]; let n = norm(x); if n > 0.1 && n < 1.0 { return scale(x, 1.0 / n); } };
        let (g, axs) = icosa();
        // nearest image of x further than `skip` away
        let near = |g: &[Xf], x: V3, skip: f64| g[1..].iter().map(|e| dist(mv(&e.r, x), x)).filter(|d| *d > skip).fold(f64::MAX, f64::min);
        let (mut out, mut ok) = (Vec::new(), true);
        // D tables: a point off the axes and its nearest image; a point within 5.6e-4 of an axis
        // (case (ii) of `link`) and its nearest image that is not a turn about that axis
        let (mut worst, mut worst_ax, n_dir) = (0.0f64, 0.0f64, 200_000);
        for n in [2usize, 3, 5] {
            let base = axs.iter().find(|x| x.1 == n).unwrap().0;
            let cell = |x: V3| (self.dsq[n][((dot(x, base).powi(2) * NC as f64) as usize).min(NC - 1)] as f64).sqrt();
            for _ in 0..n_dir { let x = dir(); worst = worst.max(near(&g, x, 0.0) / cell(x)); }
            for &(a, _) in &axs {
                for sg in [1.0, -1.0] {
                    for k in 0..200 {
                        let x = unit(add(scale(a, sg), scale(dir(), 5.6e-4 * (k % 5) as f64 / 4.0)));
                        worst_ax = worst_ax.max(near(&g, x, 0.01) / cell(x));
                    }
                }
            }
        }
        ok &= worst < 1.0 && worst_ax < 1.0;
        out.push(format!("  D tables: nearest image over the cell's bound at most {:.5} on {} directions per order, {:.5} within 5.6e-4 of an axis (both must be below 1)", worst, n_dir, worst_ax));
        // hop and kc against the elements
        let (mut dh, mut dk) = (0.0f64, 0.0f64);
        for &(a, o) in &axs { dh = dh.max((near(&g, a, 1e-6) - self.hop[o]).abs()); }
        for q in [2usize, 3, 5] {
            let b = axs.iter().find(|x| x.1 == q).unwrap().0;
            for p in [3usize, 5] {
                let a = axs.iter().find(|x| x.1 == p).unwrap().0;
                let cs: Vec<f64> = g.iter().map(|e| dot(mv(&e.r, a), b)).collect();
                for c in &cs { dk = dk.max(self.kc[p][q].iter().map(|k| (k - c).abs()).fold(f64::MAX, f64::min)); }
                for k in &self.kc[p][q] { dk = dk.max(cs.iter().map(|c| (k - c).abs()).fold(f64::MAX, f64::min)); }
            }
        }
        ok &= dh < 1e-12 && dk < 1e-12;
        out.push(format!("  hop and kc against the 60 elements: largest difference {:.1e}, {:.1e}", dh, dk));
        // axis lists: per recipe, the nearest image by the axes against the elements of the
        // recipe, and the copies of a point on each generator axis against the axes of that order
        let (mut nrec, mut da, mut dc) = (0, 0.0f64, 0.0f64);
        for (ri, x) in pq.iter().enumerate() {
            let a = match &self.ax[ri] { Some(a) => a, None => continue };
            nrec += 1;
            let el = Axes::elements(x.0, x.1, x.2, &x.3);
            for _ in 0..500 {
                let v = scale(dir(), 0.5 + 2.0 * rnd().abs());
                let by_axes = (0..31).map(|k| a.k2[k] * (dot(v, v) - (v[0] * a.x[k] + v[1] * a.y[k] + v[2] * a.z[k]).powi(2))).fold(f64::MAX, f64::min).max(0.0).sqrt();
                da = da.max((by_axes - near(&el, v, 0.0)).abs());
            }
            for (gen, off) in [([0.0, 0.0, 1.0], &a.np), ([(1.0 - x.2 * x.2).sqrt(), 0.0, x.2], &a.nq)] {
                let copies: Vec<V3> = el.iter().map(|e| mv(&e.r, gen)).collect();
                let list: Vec<V3> = (0..31).filter(|k| off[*k] == 0.0).flat_map(|k| [[a.x[k], a.y[k], a.z[k]], [-a.x[k], -a.y[k], -a.z[k]]]).collect();
                for c in &copies { dc = dc.max(list.iter().map(|l| dist(*l, *c)).fold(f64::MAX, f64::min)); }
                for l in &list { dc = dc.max(copies.iter().map(|c| dist(*l, *c)).fold(f64::MAX, f64::min)); }
            }
        }
        ok &= da < 1e-9 && dc < 1e-9;
        out.push(format!("  axis lists of {} recipes against their 60 elements: nearest image differs by at most {:.1e}, copies of the generator axes by {:.1e}", nrec, da, dc));
        (out, ok)
    }
}

/// What the filter holds against a (candidate, p, q), by test and by where the link is: in the
/// prefix the group cache judges, or after it ("last"). C_PREFIX: both pieces of the pair are in
/// that prefix.
pub const C_PRE: u16 = 1;
pub const C_END: u16 = 2;
pub const C_SEED: u16 = 4;
pub const C_LAST: u16 = 8;
pub const C_XPRE: u16 = 16;
pub const C_XLAST: u16 = 32;
pub const C_SPRE: u16 = 64;
pub const C_SLAST: u16 = 128;
pub const C_ELINK: u16 = 256;
pub const C_PREFIX: u16 = C_PRE | C_XPRE | C_SPRE;
/// Not a test: set next to the bits above where the candidate was to be noted and the list of
/// its chain node was full (`State::cap`).
pub const C_FULL: u16 = 512;
pub const NTEST: usize = 9;
const CNAMES: [&str; NTEST] = ["T3 table, prefix link", "T2 end piece", "T4 end piece and seed", "T3 table, last link", "T3 exact, prefix link", "T3 exact, last link", "T5 prefix link and seed", "T5 last link and seed", "T6 link and end piece"];
const CSHORT: [&str; NTEST] = ["T3tp", "T2", "T4", "T3tl", "T3xp", "T3xl", "T5p", "T5l", "T6"];

/// Where the tests of one (candidate, p, q) fired, by position of the link in the chain, for
/// CENTRE_CHECK: T3 by table, T3 exact, T5, T6; and the L_ bits of the table form.
#[derive(Default)]
pub struct Fired { pub tab: u32, pub own: u32, pub seed: u32, pub end: u32, pub forms: u8 }

/// A candidate the filter dropped that may have been the first at its chain node with its group
/// cache key: what it takes to fill the cache entry as the reference did (see `entry`).
#[derive(Clone, Copy)]
pub struct Dropped { pub s: f64, pub wb: V3, pub cs: f64, pub ri: u32, pub kaz: i64 }

pub const OUTS: [&str; 20] = ["prefix-overlap", "prefix-q", "overlap-quick", "overlap-centre", "overlap-sphere", "too-big", "q-prescreen", "q-proxy", "overlap-chain", "overlap", "contact", "face3", "empty", "nonmanifold", "pinch", "disconnected", "euler", "genus0", "valid", "other"];
/// The first SPHERE of them are how the reference may reject a condemned candidate.
pub const SPHERE: usize = 6;
pub fn outcome<T>(res: &Result<T, &'static str>) -> usize { match res { Ok(_) => 18, Err(r) => OUTS.iter().position(|x| x == r).unwrap_or(19) } }

/// The rule itself on the pieces of one candidate, as the reference applies it: `grp` built by
/// `from_recipe`, `c` and `inr` the pieces. best[i][j], i <= j: the most room (the smaller of the
/// two ends of the rule) with which some g rejects that pair of pieces, -1 if none does.
pub fn direct(grp: &[Xf], c: &[V3], inr: &[f64], best: &mut [[f64; 8]; 8]) {
    *best = [[-1.0; 8]; 8];
    for g in &grp[1..] {
        for i in 0..c.len() {
            let x = g.ap(c[i]);
            for j in 0..c.len() {
                let r = inr[i] + inr[j] - 1e-4;
                let d = sub(x, c[j]);
                let d2 = dot(d, d);
                if d2 > 1e-10 && d2 < r * r {
                    let room = (d2.sqrt() - LO).min(r - d2.sqrt());
                    let (a, b) = (i.min(j), i.max(j));
                    if room > best[a][b] { best[a][b] = room; }
                }
            }
        }
    }
}

/// Counters of CENTRE_CHECK. Tests are numbered as the C_ bits.
pub struct Chk {
    /// (candidate, p, q) with a 60-element recipe past the seed-overlap test, and the condemned among them
    pub seen: u64,
    pub cond: u64,
    /// by set of tests that fired, then by what the unchanged path did with the candidate
    pub out: Vec<[u64; 20]>,
    /// T3 by table, by axis and form (the L_ bits), counted once per (candidate, p, q)
    pub sub: [u64; 4],
    /// the rule applied directly: how many condemned, how many of them it does not reject, least room
    pub dir: u64,
    pub esc: u64,
    pub room: f64,
    /// per test, on the pair of pieces the test names: applied, not rejected, least room
    pub own: [(u64, u64, f64); NTEST],
    /// the rule applied directly to candidates that are kept: how many, and what rejects them
    pub kept: u64,
    pub krej: [u64; 8],
    /// largest error met in the cos between the two axes, and largest distance between their lines
    pub dev: [f64; 2],
}
impl Default for Chk { fn default() -> Chk { Chk { seen: 0, cond: 0, out: Vec::new(), sub: [0; 4], dir: 0, esc: 0, room: f64::MAX, own: [(0, 0, f64::MAX); NTEST], kept: 0, krej: [0; 8], dev: [0.0; 2] } } }
impl Chk {
    /// One (candidate, p, q) on which the tests `why` fired, and what became of it.
    #[inline]
    pub fn tally(&mut self, why: usize, outcome: usize) {
        if self.out.is_empty() { self.out.resize(1 << NTEST, [0; 20]); }
        self.out[why][outcome] += 1;
    }
    pub fn merge(&mut self, o: &Chk) {
        self.seen += o.seen;
        self.cond += o.cond;
        if !o.out.is_empty() {
            if self.out.is_empty() { self.out.resize(1 << NTEST, [0; 20]); }
            for a in 0..1 << NTEST { for b in 0..20 { self.out[a][b] += o.out[a][b]; } }
        }
        for a in 0..4 { self.sub[a] += o.sub[a]; }
        for a in 0..NTEST { self.own[a] = (self.own[a].0 + o.own[a].0, self.own[a].1 + o.own[a].1, self.own[a].2.min(o.own[a].2)); }
        self.dir += o.dir;
        self.esc += o.esc;
        self.room = self.room.min(o.room);
        self.kept += o.kept;
        for a in 0..8 { self.krej[a] += o.krej[a]; }
        for a in 0..2 { self.dev[a] = self.dev[a].max(o.dev[a]); }
    }
}

/// The filter's side of a search thread.
pub struct State<'a> {
    /// None: the filter is off
    pub tabs: Option<&'a Tabs>,
    /// CENTRE_CHECK: 0 unset, the filter drops what it condemns; N >= 1: it drops nothing, records
    /// what becomes of the condemned and applies the rule directly to every N-th
    pub check: u64,
    /// CENTRE_TIME=K: the tests run K times per candidate and nothing is dropped (to time them)
    pub time: u32,
    /// What is done for the group cache when a candidate is dropped (see `entry`). 0: it is noted
    /// in `log` unless the prefix condemns it, and its cache entry is filled if a candidate that
    /// is kept asks for it; 1, CENTRE_KEEPCACHE: it fills its cache entry on the spot, as it would
    /// without the filter; 2, CENTRE_NOLOG: nothing
    pub mode: u8,
    /// false, CENTRE_NOEXACT: only the tests that need no frame (T2, T4, T3 by table)
    pub exact: bool,
    /// (candidate, p, q) dropped
    pub dropped: u64,
    /// (candidate, p, q) seen; noted in `log`; searches of `log`; entries looked at; cache entries
    /// filled from it; the most notes at one chain node
    pub stat: [u64; 6],
    /// CENTRE_LOGCAP: the most notes kept for one chain node (64 bytes each). A candidate that
    /// finds the list full fills its cache entry on the spot instead, as under CENTRE_KEEPCACHE.
    pub cap: usize,
    /// dropped at the current chain node without a verdict on the prefix, in order, and a compact
    /// key for each (centre position in units of 1e-6, times 8, plus p) to look them up by
    pub log: Vec<Dropped>,
    pub lkk: Vec<i64>,
    pub chk: Chk,
}
impl<'a> State<'a> {
    pub fn new(tabs: Option<&'a Tabs>, check: u64, time: u32, mode: u8, exact: bool, cap: usize) -> State<'a> { State { tabs, check, time, mode, exact, dropped: 0, stat: [0; 6], cap, log: Vec::new(), lkk: Vec::new(), chk: Chk::default() } }
    /// A new chain node: the group cache starts empty, and so does the list that stands in for it.
    #[inline]
    pub fn node(&mut self) { if !self.lkk.is_empty() { self.stat[5] = self.stat[5].max(self.lkk.len() as u64); self.log.clear(); self.lkk.clear(); } }
}

/// What CENTRE_CHECK prints at the end of a run, and the lines of centre-check.tsv: the same
/// counts by set of tests that fired.
pub fn report(c: &Chk, every: u64) -> (Vec<String>, Vec<String>) {
    let pct = |a: u64, b: u64| if b > 0 { 100.0 * a as f64 / b as f64 } else { 0.0 };
    let cell = |m: usize, o: usize| if c.out.is_empty() { 0 } else { c.out[m][o] };
    let sum = |m: usize| (0..OUTS.len()).map(|o| cell(m, o)).sum::<u64>();
    let sets = 1usize << NTEST;
    // by outcome, over the sets of tests that `pick` takes
    let outs = |pick: &dyn Fn(usize) -> bool| (0..OUTS.len()).map(|o| (o, (0..sets).filter(|m| pick(*m)).map(|m| cell(m, o)).sum::<u64>())).filter(|x| x.1 > 0).map(|x| format!("{} {}", OUTS[x.0], x.1)).collect::<Vec<_>>().join(", ");
    let mut out = vec![format!("centre check: {} icosahedral (candidate, p, q), {} condemned ({:.2}%)", c.seen, c.cond, pct(c.cond, c.seen))];
    for k in 0..NTEST {
        let n = (1..sets).filter(|m| m >> k & 1 == 1).map(sum).sum::<u64>();
        // "first": on candidates that none of the tests before it in this list condemns
        let first = (1..sets).filter(|m| m >> k & 1 == 1 && m & ((1 << k) - 1) == 0).map(sum).sum::<u64>();
        out.push(format!("  {:<24} {:<5} fires on {:>13} ({:6.2}%), alone on {:>13}, first of the list on {:>13}", CNAMES[k], CSHORT[k], n, pct(n, c.seen), sum(1 << k), first));
    }
    let by = |mask: usize| (1..sets).filter(|m| m & mask != 0).map(sum).sum::<u64>();
    out.push(format!("  without the roll (T2, T4, T3 by table): {} ({:.2}%); with it as well: {} ({:.2}%)", by(0b1111), pct(by(0b1111), c.seen), by(sets - 1), pct(by(sets - 1), c.seen)));
    out.push(format!("  T3 by table, by axis and form: seed axis table {} rotation {}, end axis table {} rotation {}", c.sub[0], c.sub[1], c.sub[2], c.sub[3]));
    out.push("  what the unchanged path made of the candidates a test fires on (a candidate counts under every test that fires on it):".to_string());
    for k in 0..NTEST { out.push(format!("    {:<10} {}", CSHORT[k], outs(&|m| m >> k & 1 == 1))); }
    out.push(format!("    {:<10} {}", "condemned", outs(&|m| m != 0)));
    out.push(format!("    {:<10} {}", "kept", outs(&|m| m == 0)));
    out.push(format!("  escapes by outcome (condemned, but not rejected through inscribed spheres): {}", (1..sets).map(|m| (SPHERE..OUTS.len()).map(|o| cell(m, o)).sum::<u64>()).sum::<u64>()));
    out.push(format!("  the rule applied directly to every {} condemned ({}): escapes {}, least room {:.3e}", nth(every), c.dir, c.esc, c.room));
    for k in 0..NTEST { out.push(format!("    {:<24} its own pair: {} checked, {} not rejected, least room {:.3e}", CNAMES[k], c.own[k].0, c.own[k].1, c.own[k].2)); }
    let kn = ["no pair", "a link's own image", "a link and a copy of the seed", "a link and a copy of the end piece", "the end piece and a copy of the seed", "the end piece's own image", "the seed's own image", "two links"];
    out.push(format!("  the rule applied directly to every {} kept ({}), rejected by: {}", nth(every), c.kept, (0..8).filter(|k| c.krej[*k] > 0).map(|k| format!("{} {}", kn[k], c.krej[k])).collect::<Vec<_>>().join(", ")));
    out.push(format!("  largest error in the cos between the two axes {:.2e}, largest distance between their lines {:.2e}", c.dev[0], c.dev[1]));
    let mut tsv = vec![format!("tests\tcandidates\t{}", OUTS.join("\t"))];
    for m in 0..sets {
        if sum(m) == 0 { continue; }
        let name = if m == 0 { "kept".to_string() } else { (0..NTEST).filter(|k| m >> k & 1 == 1).map(|k| CSHORT[k]).collect::<Vec<_>>().join("+") };
        tsv.push(format!("{}\t{}\t{}", name, sum(m), (0..OUTS.len()).map(|o| cell(m, o).to_string()).collect::<Vec<_>>().join("\t")));
    }
    (out, tsv)
}
fn nth(n: u64) -> String { if n == 1 { "one".to_string() } else { format!("{}th", n) } }
