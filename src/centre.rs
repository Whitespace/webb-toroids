//! Centre filter: candidates whose pieces must overlap their own images.
//!
//! A hit fixes the group: for a 60-element recipe it is the icosahedral rotation group G with
//! centre C = s u on the seed axis, a p-fold axis along the seed axis u and a q-fold axis along
//! the end piece's axis w through C. `validate::orbit` rejects the candidate if, for a group
//! element g other than the identity and chain pieces i, j (centres c, inscribed radii inr),
//!
//!     LO < |g c_i - c_j| < inr_i + inr_j - TOL          (the rule; LO = 1e-5, TOL = 1e-4)
//!
//! Most hits fail it for a reason that takes a few scalars to see: a piece too close to C for
//! its size meets one of its own 59 images. The tests below (T2, T3, T4) name such a pair without
//! building the group. Each of them only fires when the exact group has a pair g, i, j with
//!
//!     LO + m < |g c_i - c_j| < inr_i + inr_j - TOL - m,    m = margin(r_i, r_j) = 2e-5 (1 + r_i + r_j),
//!
//! r being the distance of a piece from C. The margin is what the reference may see differently:
//!   - 1e-5 of room asked for outright;
//!   - the group cache: the reference may test with the group of an earlier hit that has the
//!     same cache key, so a centre within 1e-6 along the seed axis and a roll about it within
//!     1e-6 rad. That is the same group moved by a screw T about the seed axis, and
//!     |T g T' c_i - c_j| = |g T' c_i - T' c_j|, so the distance moves by at most
//!     2e-6 + 1e-6 (rho_i + rho_j), rho <= r the distance of a piece from the seed axis;
//!   - the generators: `entry` takes an end axis whose cos to the seed axis is within 1e-7 of
//!     the group's, which is at most 2.9e-7 rad of error in its direction (the smallest angle
//!     between a 3- or 5-fold axis and another axis is 20.9 degrees). Turning the axis of a
//!     rotation by e moves the image of a point at distance r by at most 4 e r, and a group
//!     element is a word with at most 7 rotations about the end axis (`Tabs::build` checks the
//!     recipes), so an image moves by at most 8.2e-6 r_i. The end piece's own centre is within
//!     2.9e-7 of the axis through C (the two axis lines are coplanar to 1e-7).
//! Together under 1.3e-5 + 9.2e-6 r_i + 1e-6 r_j, against 2e-5 (1 + r_i + r_j). (The solids are
//! given to 16 digits, so the errors really met are near 1e-13; CENTRE_CHECK prints them.)
//!
//! So a candidate a test condemns is rejected by the reference through inscribed spheres whoever
//! filled the cache entry it uses: it can end as prefix-overlap, prefix-q, overlap-quick,
//! overlap-centre or overlap-sphere, never further down.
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
        let phi = (1.0 + 5f64.sqrt()) / 2.0;
        let (pi, tau) = (std::f64::consts::PI, 2.0 * std::f64::consts::PI);
        let g = closure(&[Xf::about([0.0; 3], unit([0.0, 1.0, phi]), tau / 5.0), Xf::about([0.0; 3], unit([1.0, 1.0, 1.0]), tau / 3.0)], 60).unwrap();
        let axs = group_axes(&g.iter().map(|x| x.r).collect::<Vec<M3>>());
        assert!(g.len() == 60 && axs.len() == 31);
        let mut t = Tabs { dsq: Default::default(), rot2: [0.0; 6], hop: [0.0; 6], kc: Default::default() };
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
                // every angle of the cell has its nearest grid value in i0..=i1 (one more either side for rounding)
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
    /// the centre; the group carries it to the neighbouring q-fold axis, `hop[q] * db` away.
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

    /// T3, a link against its own images. `v` = the link's centre minus the group centre, r = |v|,
    /// `u` and `w` the unit directions of the p-fold (seed) and q-fold (end piece) axes through
    /// the centre. Returns the L_ bits of what fired, 0 if nothing. With lo = LO + m and
    /// hi = 2 inr - TOL - m, m = margin(r, r), the link is condemned once some g other than the
    /// identity is shown to have lo < |g c - c| < hi. Per axis a of order n, two ways:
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
}

/// What the filter holds against a (candidate, p, q): a link of the prefix the group cache judges
/// meets its own images (T3), the end piece its own image (T2), the end piece a copy of the seed
/// (T4), a link after that prefix its own images (T3).
pub const C_PRE: u8 = 1;
pub const C_END: u8 = 2;
pub const C_SEED: u8 = 4;
pub const C_LAST: u8 = 8;
const CNAMES: [&str; 4] = ["T3 prefix link", "T2 end piece", "T4 end piece and seed", "T3 last link"];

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
    pub out: [[u64; 20]; 16],
    /// T3 by axis and form (the L_ bits), counted once per (candidate, p, q)
    pub sub: [u64; 4],
    /// the rule applied directly: how many condemned, how many of them it does not reject, least room
    pub dir: u64,
    pub esc: u64,
    pub room: f64,
    /// per test, on the pair of pieces the test names: applied, not rejected, least room
    pub own: [(u64, u64, f64); 4],
    /// the rule applied directly to candidates that are kept: how many, and what rejects them
    pub kept: u64,
    pub krej: [u64; 8],
    /// largest error met in the cos between the two axes, and largest distance between their lines
    pub dev: [f64; 2],
}
impl Default for Chk { fn default() -> Chk { Chk { seen: 0, cond: 0, out: [[0; 20]; 16], sub: [0; 4], dir: 0, esc: 0, room: f64::MAX, own: [(0, 0, f64::MAX); 4], kept: 0, krej: [0; 8], dev: [0.0; 2] } } }
impl Chk {
    pub fn merge(&mut self, o: &Chk) {
        self.seen += o.seen;
        self.cond += o.cond;
        for a in 0..16 { for b in 0..20 { self.out[a][b] += o.out[a][b]; } }
        for a in 0..4 { self.sub[a] += o.sub[a]; self.own[a] = (self.own[a].0 + o.own[a].0, self.own[a].1 + o.own[a].1, self.own[a].2.min(o.own[a].2)); }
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
    /// (candidate, p, q) dropped
    pub dropped: u64,
    /// (candidate, p, q) seen; noted in `log`; searches of `log`; entries looked at; cache entries filled from it
    pub stat: [u64; 5],
    /// dropped at the current chain node without a verdict on the prefix, in order, and a compact
    /// key for each (centre position in units of 1e-6, times 8, plus p) to look them up by
    pub log: Vec<Dropped>,
    pub lkk: Vec<i64>,
    pub chk: Chk,
}
impl<'a> State<'a> {
    pub fn new(tabs: Option<&'a Tabs>, check: u64, time: u32, mode: u8) -> State<'a> { State { tabs, check, time, mode, dropped: 0, stat: [0; 5], log: Vec::new(), lkk: Vec::new(), chk: Chk::default() } }
    /// A new chain node: the group cache starts empty, and so does the list that stands in for it.
    #[inline]
    pub fn node(&mut self) { if !self.lkk.is_empty() { self.log.clear(); self.lkk.clear(); } }
}

/// What CENTRE_CHECK prints at the end of a run.
pub fn report(c: &Chk, every: u64) -> Vec<String> {
    let pct = |a: u64, b: u64| if b > 0 { 100.0 * a as f64 / b as f64 } else { 0.0 };
    let sum = |m: usize| c.out[m].iter().sum::<u64>();
    let name = |m: usize| if m == 0 { "kept".to_string() } else { (0..4).filter(|k| m >> k & 1 == 1).map(|k| ["T3pre", "T2", "T4", "T3last"][k]).collect::<Vec<_>>().join("+") };
    let mut out = vec![format!("centre check: {} icosahedral (candidate, p, q), {} condemned ({:.2}%)", c.seen, c.cond, pct(c.cond, c.seen))];
    for k in 0..4 {
        out.push(format!("  {:<22} fires on {:>13} ({:6.2}%), alone on {:>13}", CNAMES[k], (1..16).filter(|m| m >> k & 1 == 1).map(sum).sum::<u64>(), pct((1..16).filter(|m| m >> k & 1 == 1).map(sum).sum::<u64>(), c.seen), sum(1 << k)));
    }
    out.push(format!("  T3 by axis and form: seed axis table {} rotation {}, end axis table {} rotation {}", c.sub[0], c.sub[1], c.sub[2], c.sub[3]));
    out.push("  tests that fired, and what the unchanged path made of the candidate:".to_string());
    for m in 0..16 {
        if sum(m) == 0 { continue; }
        out.push(format!("    {:<18} {:>13}: {}", name(m), sum(m), (0..OUTS.len()).filter(|o| c.out[m][*o] > 0).map(|o| format!("{} {}", OUTS[o], c.out[m][o])).collect::<Vec<_>>().join(", ")));
    }
    out.push(format!("  escapes by outcome (condemned, but not rejected through inscribed spheres): {}", (1..16).map(|m| c.out[m][SPHERE..].iter().sum::<u64>()).sum::<u64>()));
    out.push(format!("  the rule applied directly to every {} condemned ({}): escapes {}, least room {:.3e}", nth(every), c.dir, c.esc, c.room));
    for k in 0..4 { out.push(format!("    {:<22} its own pair: {} checked, {} not rejected, least room {:.3e}", CNAMES[k], c.own[k].0, c.own[k].1, c.own[k].2)); }
    let kn = ["no pair", "a link's own image", "a link and a copy of the seed", "a link and a copy of the end piece", "the end piece and a copy of the seed", "the end piece's own image", "the seed's own image", "two links"];
    out.push(format!("  the rule applied directly to every {} kept ({}), rejected by: {}", nth(every), c.kept, (0..8).filter(|k| c.krej[*k] > 0).map(|k| format!("{} {}", kn[k], c.krej[k])).collect::<Vec<_>>().join(", ")));
    out.push(format!("  largest error in the cos between the two axes {:.2e}, largest distance between their lines {:.2e}", c.dev[0], c.dev[1]));
    out
}
fn nth(n: u64) -> String { if n == 1 { "one".to_string() } else { format!("{}th", n) } }
