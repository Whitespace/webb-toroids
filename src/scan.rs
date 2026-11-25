//! The scan engine: what `scan` in main.rs finds, reorganised around what chain nodes share.
//!
//! A scan asks, for one chain node and one table, which (row, end piece) pairs have the end
//! piece's axis coplanar with the seed axis at an allowed angle. Everything up to the
//! coplanarity test depends only on the direction `u` in which the node sees the seed axis, and
//! nodes share it: the children of a node through the links of one rotation class have the same
//! rotation, and so do their children through the same through link. So the work is in three
//! parts:
//!
//! - the direction pass, once per (set of nodes with one rotation, table): the merged directions
//!   at an allowed angle to `u`. Blocks of grid cells, then the cells of the opened blocks, are
//!   tested against their own radius, the directions of the opened cells in blocks.
//! - the memo, once per (set of nodes, table): for every (rotation class, end direction) pair at
//!   an allowed angle that this seed can use at all, the plane normal N and a range for o . N
//!   outside which the pair has no match (from two bounding spheres: the translations of the
//!   class's rows, the axis lines of the direction). The lines of a pair are worked out when a
//!   node first needs them, and kept.
//! - the node pass, once per node: one vector pass over the pairs, then for the few pairs in
//!   range the rows of the class against the lines of the direction, without a branch per row:
//!   on heavy seeds half the rows compared are matches, and a branch per row is mispredicted.
//!
//! With `o` a point of the seed axis in the node frame, r the rotation of a class and t_k the
//! translation of its row k, wd an end axis direction in the exit frame and lp_l a point of its
//! line l, `ul = r^T u`, `nn = ul x wd`:
//!
//!     coplanar:                    (o - t_k) . N  ==  a_l         N = r nn,  a_l = lp_l . nn
//!     centre along the seed axis:  s = b_l - (o - t_k) . M        M = r (wd x nn) / |nn|^2,
//!                                                                 b_l = (lp_l x wd) . nn / |nn|^2
//!
//! These are the tests of `scan` with the node's part split off, and the tolerances are the
//! same, so the candidates are the same; `entry` decides exactly, as before.

use crate::geom::*;
use crate::simd::W;
use crate::{Ctx, Points, RotClass, Tables};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

/// no memo node: the scans of `scan`
pub const NONE: usize = usize::MAX;
/// a memo pair whose lines are not worked out yet
const NOT: u32 = u32::MAX;
/// The rows of a rotation class are held in blocks of this many.
const RB: usize = 4;
/// `expand` copies the end pieces of a line this many at a time.
const XW: usize = 8;
/// The coplanarity tolerance of `scan`, and a hair more for ranges that must hold every match.
const TOL: f64 = 1e-5;
const TOLR: f64 = 1.0001e-5;
/// How near an allowed |cos| a merged direction must be, in single precision, for its pairs to
/// get the exact test (1e-6, in double precision, on the pair's own direction). A merged
/// direction is within 1.8e-7 of each of its pairs, and rounding adds under 4e-7.
const NEAR_F32: f32 = 3e-6;

/// A single-precision copy of `n` directions in blocks of `W`: the x, y and z columns of each
/// block side by side, so the directions of a grid cell are one short run of memory and a block
/// is tested at once. The last block is padded with zeros.
pub fn blocks(n: usize, get: impl Fn(usize) -> V3) -> Vec<[[f32; W]; 3]> {
    (0..(n + W - 1) / W).map(|b| {
        let mut blk = [[0f32; W]; 3];
        for i in 0..W.min(n - b * W) { let x = get(b * W + i); for a in 0..3 { blk[a][i] = x[a] as f32; } }
        blk
    }).collect()
}

/// A rotation class as the engine reads it: rotation, a sphere (centre `tc`, radius `rho`)
/// that holds the translations of its rows, exit polygon, and its `k` rows: blocks `b0..` of
/// `Flat::tb` and `Flat::ids`.
struct Cls { r: M3, tc: V3, rho: f64, hn: u32, b0: u32, k: u32 }

/// What the engine reads from one table (a kind and a polygon), in flat arrays: the classes;
/// their rows class by class in blocks of `RB`, translations (x, y and z columns) in `tb` and
/// numbers in the table's list (link or compound row) in `ids`, a class's last block filled up
/// with NaN, which fails every comparison; per grid cell a single-precision centre `cc` and
/// its own radius `crad` (every direction in the cell is within that chord of the centre), with
/// `W` unused cells at the end so that any `W` cells can be read at once; and the same per
/// block of cells in `kc`, `krad`.
#[derive(Default)]
pub struct Flat {
    cls: Vec<Cls>, tb: Vec<[[f64; RB]; 3]>, ids: Vec<[u32; RB]>,
    cc: [Vec<f32>; 3], crad: Vec<f32>, kc: [Vec<f32>; 3], krad: Vec<f32>,
    /// the directions of a table without a grid (a grid has its own copy)
    p: Vec<[[f32; W]; 3]>,
    /// bits a row number takes
    rbits: u32,
}

impl Flat {
    pub fn new(classes: &[RotClass], pt: &Points) -> Flat {
        let mut f = Flat::default();
        let mut top = 0;
        for c in classes {
            let k = c.t.len();
            let mut tc = [0.0; 3];
            for t in &c.t { tc = add(tc, scale(*t, 1.0 / k as f64)); }
            // rounded up
            let rho = c.t.iter().map(|t| dist(*t, tc)).fold(0.0, f64::max) * (1.0 + 1e-9) + 1e-12;
            f.cls.push(Cls { r: c.r, tc, rho, hn: c.hn as u32, b0: f.tb.len() as u32, k: k as u32 });
            for b in 0..(k + RB - 1) / RB {
                let (mut t, mut id) = ([[f64::NAN; RB]; 3], [0u32; RB]);
                for i in 0..RB.min(k - b * RB) {
                    for a in 0..3 { t[a][i] = c.t[b * RB + i][a]; }
                    id[i] = c.links[b * RB + i];
                }
                f.tb.push(t);
                f.ids.push(id);
            }
            for &li in &c.links { top = top.max(li); }
        }
        f.rbits = 32 - (top | 1).leading_zeros();
        match &pt.grid {
            Some(g) => {
                let dir = |pi: usize| [pt.w[0][pi], pt.w[1][pi], pt.w[2][pi]];
                // the radius of a set of directions about a centre, rounded up
                let rad = |c: V3, a: usize, b: usize| ((a..b).map(|pi| dist(dir(pi), c)).fold(0.0, f64::max) * 1.00001 + 1e-7) as f32;
                for a in 0..3 { f.cc[a] = (0..g.n + W).map(|ce| if ce < g.n { g.c[a][ce] as f32 } else { 0.0 }).collect(); }
                f.crad = (0..g.n + W).map(|ce| if ce < g.n { rad([g.c[0][ce], g.c[1][ce], g.c[2][ce]], g.start[ce] as usize, g.start[ce + 1] as usize) } else { 0.0 }).collect();
                let nk = g.cb.len() - 1;
                let pad = (nk + W - 1) / W * W;
                for a in 0..3 { f.kc[a] = vec![0.0; pad]; }
                f.krad = vec![0.0; pad];
                for b in 0..nk {
                    let (p0, p1) = (g.start[g.cb[b] as usize] as usize, g.start[g.cb[b + 1] as usize] as usize);
                    let mut sum = [0.0; 3];
                    for pi in p0..p1 { sum = add(sum, dir(pi)); }
                    let c = unit(sum);
                    for a in 0..3 { f.kc[a][b] = c[a] as f32; }
                    f.krad[b] = rad(c, p0, p1);
                }
            }
            None => f.p = blocks(pt.n, |k| [pt.w[0][k], pt.w[1][k], pt.w[2][k]]),
        }
        f
    }
    pub fn bytes(&self) -> usize {
        self.cls.capacity() * std::mem::size_of::<Cls>() + self.tb.capacity() * 24 * RB + self.ids.capacity() * 4 * RB + (self.crad.capacity() + self.krad.capacity()) * 4
            + self.cc.iter().chain(&self.kc).map(|v| v.capacity() * 4).sum::<usize>() + self.p.capacity() * 12 * W
    }
}

/// What one seed can use behind one polygon. An end piece counts at angle i (an entry of
/// `scos`) if it has an axis order that some recipe accepts there and passes the seed-ordering
/// rule: the two conditions of `scan` that depend on the seed and the end piece only.
/// `ent[off[i * nl + l]..off[i * nl + l + 1]]` are those end pieces on axis line l, in table
/// order. For direction d at angle i, bit i of `dmask[d]` says whether it has any, and the
/// sphere `lc[i * nd + d]`, `lr[i * nd + d]` holds the lines that have: for each the point
/// nearest the origin, which gives the same a_l as any other point of the line. `ent` has `XW`
/// unused entries at the end, so that `XW` entries can be read from any place in it.
#[derive(Default)]
struct SeedOk { dmask: Vec<u32>, off: Vec<u32>, ent: Vec<u32>, nl: usize, nd: usize, lc: Vec<V3>, lr: Vec<f64> }

/// A memo pair: class `c` (its rows are blocks `b0..`, `k` of them rows), end direction `d`,
/// angle `qi`; `fi` is its entry in `Memo::fl` once a node has needed its lines (`NOT` until then).
#[derive(Clone, Copy)]
struct Pair { c: u32, b0: u32, k: u32, fi: u32, d: u16, qi: u8 }
/// The lines of use of a pair, `nl` of them at `la`, `lb`, `ll[l0..]`; where their end pieces
/// are in `SeedOk::off`, less the line number (`bq`); M; and the smallest centre distance the
/// seed allows at this angle.
struct Lines { l0: u32, nl: u32, bq: u32, m: V3, rex: f64 }

/// One table as seen from one seed axis direction `u`: the (class, direction) pairs at an
/// allowed angle that the seed can use. Per pair, in columns padded to `W`: the normal N of
/// the plane through the seed axis direction and the end axis direction; a range `lo..hi` of
/// h = o . N outside which no row and line of the pair are coplanar with the seed axis; and a
/// range `a0..a1` that holds the a_l of its lines. The ranges come from the two spheres at
/// first and are exact once a node has needed the lines.
#[derive(Default)]
pub struct Memo { built: bool, u: V3, n: [Vec<f64>; 3], lo: Vec<f64>, hi: Vec<f64>, a0: Vec<f64>, a1: Vec<f64>, pr: Vec<Pair>, fl: Vec<Lines>, la: Vec<f64>, lb: Vec<f64>, ll: Vec<u32> }

/// The memos of a set of chain nodes with one rotation and open polygon, one per table kind,
/// built when first asked for; `kids[t]` is the node of their children through through link t.
#[derive(Default)]
struct MNode { memos: Vec<Memo>, kids: Vec<usize> }

// the counters of SCANSTAT
const TREES: usize = 0;
const MEMOS: usize = 1;
const NODES: usize = 2;
const CELLS: usize = 3;
const OPENED: usize = 4;
const POINTS: usize = 5;
const NEAR: usize = 6;
const ANGLE: usize = 7;
const UNUS: usize = 8;
const PAIRS: usize = 9;
const FILLS: usize = 10;
const VISITS: usize = 11;
const INRANGE: usize = 12;
const CMPS: usize = 13;
const MATCHES: usize = 14;
const KEPT: usize = 15;
const CANDS: usize = 16;
const NS_DIR: usize = 17;
const NS_MEMO: usize = 18;
const NS_NODE: usize = 19;
const NS_SORT: usize = 20;
const CHK: usize = 21;
const CHK_EDGE: usize = 22;
const CHK_BAD: usize = 23;
const REACH: usize = 24;
const LINES: usize = 25;
const NS_CELL: usize = 26;
const PMATCH: usize = 27;
const NS_EXP: usize = 28;
const ROW1: usize = 29;
const ROWS: usize = 30;
const ROWB: usize = 31;
const NST: usize = 32;
static G_ST: [AtomicU64; NST] = [const { AtomicU64::new(0) }; NST];
/// seeds the engine could not serve (`Eng::seed`)
static G_OFF: AtomicU64 = AtomicU64::new(0);

/// The engine's state for one seed on one thread.
pub struct Eng {
    /// off: every scan is the scan of main.rs (`--old-scan`, or a job the engine does not serve)
    pub on: bool,
    /// SCANSTAT: count and time the parts; SCAN_CHECK: run `scan` as well at every node and compare
    stat: bool,
    check: bool,
    ok: Vec<SeedOk>,
    /// the distinct |cos| of the seed's allowed angles
    sabs: Vec<f32>,
    /// memo nodes, a stack: `nodes[..top]` are in use
    nodes: Vec<MNode>,
    top: usize,
    // buffers of one scan, kept for reuse
    qs: Vec<u32>,
    pts: Vec<u32>,
    hb: Vec<f64>,
    ix: Vec<u32>,
    hk: Vec<[f64; RB]>,
    sm: Vec<[f64; RB]>,
    recs: Vec<(u32, u32)>,
    rtmp: Vec<(u32, u32)>,
    etmp: Vec<u32>,
    bits: Vec<u64>,
    old: Vec<(u32, u32)>,
    st: [u64; NST],
}

impl Eng {
    pub fn new(on: bool) -> Eng {
        let check = std::env::var("SCAN_CHECK").is_ok();
        Eng { on, stat: std::env::var("SCANSTAT").is_ok() || check, check, ok: Vec::new(), sabs: Vec::new(), nodes: Vec::new(), top: 0, qs: Vec::new(), pts: Vec::new(), hb: Vec::new(), ix: Vec::new(),
            hk: Vec::new(), sm: Vec::new(), recs: Vec::new(), rtmp: Vec::new(), etmp: Vec::new(), bits: Vec::new(), old: Vec::new(), st: [0; NST] }
    }

    /// Per seed: which end pieces it can use at which of its angles.
    pub fn seed(&mut self, tab: &Tables, scos: &[f64], sqm: &[u8], ordered: bool, seed: usize) {
        if !self.on { return; }
        // the angle index must fit the masks, a direction 16 bits, and a (polygon, angle, line)
        // the 32 bits of a record (`node`); no job comes near any of these limits (17 angles at most)
        if scos.len() > 32 || tab.ud.len() > 16 || tab.ud.iter().any(|ud| ud.n >= 1 << 16 || scos.len() * ud.lp.len() >= 1 << 28) {
            // correct but slow, so say so (once; `report` gives the number of seeds)
            if G_OFF.fetch_add(1, Ordering::Relaxed) == 0 {
                crate::say(format!("scan engine: off for a seed of solid {} ({} allowed angles, polygon sizes up to {}, directions up to {}): beyond its packing limits, so this seed and any like it run the old scan (same results, slower)",
                    seed, scos.len(), tab.ud.len() - 1, tab.ud.iter().map(|ud| ud.n).max().unwrap_or(0)));
            }
            self.on = false;
            return;
        }
        self.sabs.clear();
        for c in scos { let a = c.abs() as f32; if !self.sabs.contains(&a) { self.sabs.push(a); } }
        self.bits.clear();
        self.bits.resize(tab.ax.iter().map(|v| v.len()).max().unwrap_or(0) / 64 + 1, 0);
        self.ok = tab.ud.iter().map(|ud| {
            let (nl, nd) = (ud.lp.len(), ud.n);
            let mut so = SeedOk { dmask: vec![0; nd], off: Vec::with_capacity(scos.len() * nl + 1), ent: Vec::new(), nl, nd, lc: vec![[0.0; 3]; scos.len() * nd], lr: vec![0.0; scos.len() * nd] };
            for i in 0..scos.len() {
                for l in 0..nl {
                    so.off.push(so.ent.len() as u32);
                    for m in ud.lent[l] as usize..ud.lent[l + 1] as usize {
                        if ud.qm[m] & sqm[i] == 0 || (ordered && ud.ge3[m] && (ud.solid[m] as usize) < seed) { continue; }
                        so.ent.push(ud.ent[m]);
                    }
                }
            }
            so.off.push(so.ent.len() as u32);
            so.ent.resize(so.ent.len() + XW, 0);
            for i in 0..scos.len() {
                for d in 0..nd {
                    // a line's point nearest the origin: a_l = lp . nn with nn at right angles to wd
                    let wd = [ud.w[0][d], ud.w[1][d], ud.w[2][d]];
                    let ls: Vec<V3> = (ud.lstart[d] as usize..ud.lstart[d + 1] as usize).filter(|l| so.off[i * nl + l] < so.off[i * nl + l + 1]).map(|l| sub(ud.lp[l], scale(wd, dot(ud.lp[l], wd)))).collect();
                    if ls.is_empty() { continue; }
                    so.dmask[d] |= 1 << i;
                    let mut c = [0.0; 3];
                    for p in &ls { c = add(c, scale(*p, 1.0 / ls.len() as f64)); }
                    so.lc[i * nd + d] = c;
                    so.lr[i * nd + d] = ls.iter().map(|p| dist(*p, c)).fold(0.0, f64::max) * (1.0 + 1e-9) + 1e-12;
                }
            }
            so
        }).collect();
    }

    /// A fresh memo node on top of the stack.
    fn node(&mut self) -> usize {
        if self.top == self.nodes.len() { self.nodes.push(MNode::default()); }
        let nd = &mut self.nodes[self.top];
        for m in &mut nd.memos { m.built = false; }
        nd.kids.clear();
        self.top += 1;
        self.top - 1
    }
    /// The memo node for a new set of chain nodes with one rotation (`NONE` when the engine is off).
    pub fn root(&mut self) -> usize {
        if !self.on { return NONE; }
        self.st[TREES] += 1;
        self.node()
    }
    pub fn mark(&self) -> usize { self.top }
    /// Give back every node from `mark` up.
    pub fn release(&mut self, mark: usize) { self.top = mark; }
    /// The memo node of the children through through link `ti` (of `nt`) of the nodes of `mi`,
    /// and whether the caller owns it and must release it after use. With many through links
    /// per polygon (no `--links struts`) keeping one node per link alive would hold too many
    /// memos at once; then every child gets a node of its own.
    pub fn kid(&mut self, mi: usize, ti: usize, nt: usize) -> (usize, bool) {
        if mi == NONE { return (NONE, false); }
        if nt > 8 { return (self.node(), true); }
        if self.nodes[mi].kids.len() < nt { self.nodes[mi].kids.resize(nt, NONE); }
        if self.nodes[mi].kids[ti] == NONE { let k = self.node(); self.nodes[mi].kids[ti] = k; }
        (self.nodes[mi].kids[ti], false)
    }
    /// Move the seed's counters to the totals.
    pub fn flush(&mut self) {
        for k in 0..NST { if self.st[k] > 0 { G_ST[k].fetch_add(self.st[k], Ordering::Relaxed); self.st[k] = 0; } }
    }
}

/// The lines of SCANSTAT and SCAN_CHECK for the end of a run. The times are wall-clock sums
/// over the threads.
pub fn report() -> Vec<String> {
    let g = |k: usize| G_ST[k].load(Ordering::Relaxed);
    let s = |k: usize| g(k) as f64 / 1e9;
    let mut out = Vec::new();
    if G_OFF.load(Ordering::Relaxed) > 0 { out.push(format!("scan engine: off for {} seeds (packing limits), which ran the old scan", G_OFF.load(Ordering::Relaxed))); }
    if std::env::var("SCANSTAT").is_ok() && g(NODES) > 0 {
        out.push(format!("scan: classes {} memos {} node scans {}", g(TREES), g(MEMOS), g(NODES)));
        out.push(format!("scan: direction pass {:.2}s (cells {:.2}s): cells {} opened {} directions tested {} near an allowed angle {}", s(NS_DIR), s(NS_CELL), g(CELLS), g(OPENED), g(POINTS), g(NEAR)));
        out.push(format!("scan: memo build {:.2}s: pairs at an allowed angle {} of no use to the seed {} kept {}", s(NS_MEMO), g(ANGLE), g(UNUS), g(PAIRS)));
        out.push(format!("scan: node pass {:.2}s: pairs {} skipped by range {} no row in reach of the lines {} lines worked out for {} ({} lines) pairs with a match {} line comparisons {} matches {} in range {}",
            s(NS_NODE), g(VISITS), g(VISITS) - g(INRANGE), g(INRANGE) - g(REACH), g(FILLS), g(LINES), g(PMATCH), g(CMPS), g(MATCHES), g(KEPT)));
        out.push(format!("scan: sort {:.2}s, expand {:.2}s: rows with one line {} with several and up to 16 end pieces {} with more {} candidates {}", s(NS_SORT), s(NS_EXP), g(ROW1), g(ROWS), g(ROWB), g(CANDS)));
    }
    if std::env::var("SCAN_CHECK").is_ok() {
        out.push(format!("scan check: {} node scans compared with the old scan, {} candidates differ at a loose tolerance, {} differ and pass the exact tests", g(CHK), g(CHK_EDGE), g(CHK_BAD)));
    }
    out
}

fn table(tab: &Tables, kind: usize, n: usize) -> (&Flat, &Points) {
    if kind < 2 { (&tab.fl[kind][n], &tab.pt[kind][n]) } else { let c = &tab.at[kind - 2]; (&c.fl[n], &c.pt[n]) }
}

/// Which of `W` grid cells (or blocks of cells), given by centre and radius, can hold a direction
/// within NEAR_F32 of an allowed |cos| `sabs` to `uf`, and whether any can. A cell can only if
/// its centre is that near, give or take what a step of the cell's radius r can change: for
/// unit x, c and u with |x - c| <= r, |u.x - u.c| <= r sqrt(1 - (u.c)^2) + r^2 / 2. The 2e-6
/// under the root and the last term cover NEAR_F32 and single-precision rounding on both sides.
#[inline(always)]
fn cells(uf: [f32; 3], sabs: &[f32], x: &[f32], y: &[f32], z: &[f32], r: &[f32]) -> ([bool; W], bool) {
    let mut c = [0f32; W];
    for i in 0..W { c[i] = uf[0] * x[i] + uf[1] * y[i] + uf[2] * z[i]; }
    let mut d = [f32::MAX; W];
    for s in sabs { for i in 0..W { let e = (c[i].abs() - s).abs(); d[i] = if e < d[i] { e } else { d[i] }; } }
    let mut open = [false; W];
    for i in 0..W { open[i] = d[i] <= r[i] * ((1.0 - c[i] * c[i]).max(0.0) + 2e-6).sqrt() + 0.5 * r[i] * r[i] + (NEAR_F32 + 2e-6); }
    let mut any = false;
    for i in 0..W { any |= open[i]; }
    (open, any)
}

/// The memo of one table for seed axis direction `u`: the direction pass, then the pairs.
#[cfg_attr(feature = "prof", inline(never))]
fn build<const ST: bool>(m: &mut Memo, tab: &Tables, fl: &Flat, pt: &Points, u: V3, scos: &[f64], ok: &[SeedOk], sabs: &[f32], qs: &mut Vec<u32>, pts: &mut Vec<u32>, st: &mut [u64; NST]) {
    let t0 = ST.then(Instant::now);
    m.built = true;
    m.u = u;
    for a in 0..3 { m.n[a].clear(); }
    m.lo.clear();
    m.hi.clear();
    m.a0.clear();
    m.a1.clear();
    m.pr.clear();
    m.fl.clear();
    m.la.clear();
    m.lb.clear();
    m.ll.clear();
    qs.clear();
    pts.clear();
    // The direction pass, in single precision: which merged directions are within NEAR_F32 of
    // an allowed |cos| (the exact test follows per pair, as in `scan`). First the blocks to look at.
    let uf = [u[0] as f32, u[1] as f32, u[2] as f32];
    let p = match &pt.grid { Some(g) => &g.p, None => &fl.p };
    if let Some(g) = &pt.grid {
        // First the blocks of cells, then the cells of the blocks that may hold such a direction.
        let (mut nextq, nk) = (0, g.cb.len() - 1);
        for (ki, (((x, y), z), r)) in fl.kc[0].chunks_exact(W).zip(fl.kc[1].chunks_exact(W)).zip(fl.kc[2].chunks_exact(W)).zip(fl.krad.chunks_exact(W)).enumerate() {
            let (open, any) = cells(uf, sabs, x, y, z, r);
            if !any { continue; }
            for i in 0..W {
                let b = ki * W + i;
                if !open[i] || b >= nk { continue; }
                let (c0, c1) = (g.cb[b] as usize, g.cb[b + 1] as usize);
                if ST { st[CELLS] += (c1 - c0) as u64; }
                let mut c = c0;
                while c < c1 {
                    let (open, any) = cells(uf, sabs, &fl.cc[0][c..c + W], &fl.cc[1][c..c + W], &fl.cc[2][c..c + W], &fl.crad[c..c + W]);
                    if any {
                        for ce in c..c1.min(c + W) {
                            if !open[ce - c] { continue; }
                            let (a, b) = (g.start[ce] as usize, g.start[ce + 1] as usize);
                            if ST { st[OPENED] += 1; }
                            // whole blocks of directions, each once: one can straddle two cells
                            let q1 = (b - 1) / W;
                            for q in (a / W).max(nextq)..=q1 { qs.push(q as u32); }
                            nextq = nextq.max(q1 + 1);
                        }
                    }
                    c += W;
                }
            }
        }
        if ST { st[CELLS] += nk as u64; }
    } else { qs.extend(0..p.len() as u32); }
    if ST { st[NS_CELL] += t0.unwrap().elapsed().as_nanos() as u64; }
    for &q in qs.iter() {
        let b = &p[q as usize];
        let mut a = [0f32; W];
        for i in 0..W { a[i] = (uf[0] * b[0][i] + uf[1] * b[1][i] + uf[2] * b[2][i]).abs(); }
        let mut d = [f32::MAX; W];
        for s in sabs { for i in 0..W { let e = (a[i] - s).abs(); d[i] = if e < d[i] { e } else { d[i] }; } }
        let mut any = false;
        for i in 0..W { any |= d[i] < NEAR_F32; }
        if any { for i in 0..W { if d[i] < NEAR_F32 && q as usize * W + i < pt.n { pts.push(q * W as u32 + i as u32); } } }
    }
    let t1 = ST.then(Instant::now);
    // The pairs behind those directions.
    for &pi in pts.iter() {
        let pi = pi as usize;
        for &(c, d) in &pt.mem[pt.start[pi] as usize..pt.start[pi + 1] as usize] {
            let cl = &fl.cls[c as usize];
            let (r, hn, d) = (&cl.r, cl.hn as usize, d as usize);
            // the seed axis direction in the exit frame: transpose(r) * u
            let ul = [u[0] * r[0][0] + u[1] * r[1][0] + u[2] * r[2][0], u[0] * r[0][1] + u[1] * r[1][1] + u[2] * r[2][1], u[0] * r[0][2] + u[1] * r[1][2] + u[2] * r[2][2]];
            let ud = &tab.ud[hn];
            let wd = [ud.w[0][d], ud.w[1][d], ud.w[2][d]];
            let cs = dot(ul, wd);
            let qi = match scos.iter().position(|c| (c - cs).abs() < 1e-6) { Some(i) => i, None => continue };
            if ST { st[ANGLE] += 1; }
            // no end piece with this axis direction is of use to this seed at this angle
            let so = &ok[hn];
            if so.dmask[d] >> qi & 1 == 0 { if ST { st[UNUS] += 1; } continue; }
            let nn = cross(ul, wd);
            let nv = mv(r, nn);
            // At a match h = o . N = a_l + t_k . N. Both terms are within the radius of their
            // sphere of its centre's, the radius rounded up.
            let len = dot(nn, nn).sqrt() * 1.0000001;
            let (mt, ml) = (dot(cl.tc, nv), dot(so.lc[qi * so.nd + d], nn));
            let (rt, rl) = (cl.rho * len, so.lr[qi * so.nd + d] * len + 1e-9);
            for a in 0..3 { m.n[a].push(nv[a]); }
            m.lo.push(mt + ml - rt - rl - TOLR);
            m.hi.push(mt + ml + rt + rl + TOLR);
            m.a0.push(ml - rl);
            m.a1.push(ml + rl);
            m.pr.push(Pair { c, b0: cl.b0, k: cl.k, fi: NOT, d: d as u16, qi: qi as u8 });
        }
    }
    let pad = (m.pr.len() + W - 1) / W * W;
    for a in 0..3 { m.n[a].resize(pad, 0.0); }
    // padding is never in range
    m.lo.resize(pad, 1e300);
    m.hi.resize(pad, -1e300);
    if ST {
        st[MEMOS] += 1;
        st[POINTS] += (qs.len() * W) as u64;
        st[NEAR] += pts.len() as u64;
        st[PAIRS] += m.pr.len() as u64;
        st[NS_DIR] += (t1.unwrap() - t0.unwrap()).as_nanos() as u64;
        st[NS_MEMO] += t1.unwrap().elapsed().as_nanos() as u64;
    }
}

/// The lines of pair `pi`, when a node first has a row in their reach: a_l and b_l of the
/// lines of use, M, and exact ranges in place of those from the spheres. `tlo..thi` holds the
/// t_k . N of the class's rows.
#[cfg_attr(feature = "prof", inline(never))]
fn fill(m: &mut Memo, pi: usize, tlo: f64, thi: f64, tab: &Tables, fl: &Flat, ok: &[SeedOk], srex: &[f64]) {
    let (c, d, qi) = (m.pr[pi].c as usize, m.pr[pi].d as usize, m.pr[pi].qi as usize);
    let (cl, u) = (&fl.cls[c], m.u);
    let (r, hn) = (&cl.r, cl.hn as usize);
    let ul = [u[0] * r[0][0] + u[1] * r[1][0] + u[2] * r[2][0], u[0] * r[0][1] + u[1] * r[1][1] + u[2] * r[2][1], u[0] * r[0][2] + u[1] * r[1][2] + u[2] * r[2][2]];
    let ud = &tab.ud[hn];
    let wd = [ud.w[0][d], ud.w[1][d], ud.w[2][d]];
    let nn = cross(ul, wd);
    let nn2 = dot(nn, nn);
    let (so, lx, l0) = (&ok[hn], &tab.lxw[hn], m.la.len());
    let (mut alo, mut ahi) = (f64::MAX, f64::MIN);
    for l in ud.lstart[d] as usize..ud.lstart[d + 1] as usize {
        // only lines that carry an end piece of use
        if so.off[qi * so.nl + l] == so.off[qi * so.nl + l + 1] { continue; }
        let a = dot(ud.lp[l], nn);
        alo = alo.min(a);
        ahi = ahi.max(a);
        m.la.push(a);
        m.lb.push(dot(lx[l], nn) / nn2);
        m.ll.push(l as u32);
    }
    m.a0[pi] = alo;
    m.a1[pi] = ahi;
    // the caller's range of t_k . N is good to rounding; 1e-9 is far more than that
    m.lo[pi] = alo + tlo - TOLR - 1e-9;
    m.hi[pi] = ahi + thi + TOLR + 1e-9;
    m.pr[pi].fi = m.fl.len() as u32;
    m.fl.push(Lines { l0: l0 as u32, nl: (m.la.len() - l0) as u32, bq: ((hn as u32) << 28) + (qi * so.nl) as u32, m: scale(mv(r, cross(wd, nn)), 1.0 / nn2), rex: srex[qi] - 2e-6 });
}

/// One node against a memo. `o` is the node's point of the seed axis. Leaves in `recs` one
/// record per (row, line) that is coplanar with the seed axis and meets it within the limits:
/// the row's number, and where the line's end pieces of use are (polygon, then the index into
/// `SeedOk::off`).
#[cfg_attr(feature = "prof", inline(never))]
fn node<const ST: bool>(m: &mut Memo, tab: &Tables, fl: &Flat, ok: &[SeedOk], srex: &[f64], o: V3, maxrad: f64, inside: (f64, f64), hb: &mut Vec<f64>, ix: &mut Vec<u32>, hks: &mut Vec<[f64; RB]>, sms: &mut Vec<[f64; RB]>, recs: &mut Vec<(u32, u32)>, st: &mut [u64; NST]) {
    let pad = m.lo.len();
    if hb.len() < pad { hb.resize(pad, 0.0); }
    if ix.len() < pad + W { ix.resize(pad + W, 0); }
    // h = o . N for every pair, and the pairs whose range holds it
    let mut nin = 0;
    for (c, ((((x, y), z), lo), hi)) in m.n[0].chunks_exact(W).zip(m.n[1].chunks_exact(W)).zip(m.n[2].chunks_exact(W)).zip(m.lo.chunks_exact(W)).zip(m.hi.chunks_exact(W)).enumerate() {
        let hc = &mut hb[c * W..c * W + W];
        let mut f = [false; W];
        for i in 0..W {
            let h = o[0] * x[i] + o[1] * y[i] + o[2] * z[i];
            hc[i] = h;
            f[i] = (h >= lo[i]) & (h <= hi[i]);
        }
        for i in 0..W { ix[nin] = (c * W + i) as u32; nin += f[i] as usize; }
    }
    let (mut reach, mut fills, mut lines, mut cmps, mut matches, mut pm) = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    // the records are written at `recs[n]`, and `n` moves on for those that are kept
    let mut n = 0;
    let (c1, i0, i1) = (maxrad + 1e-6, inside.0 + 1e-6, inside.1 - 1e-6);
    for &pi in &ix[..nin] {
        let (pi, h) = (pi as usize, hb[pi as usize]);
        let p = m.pr[pi];
        let nv = [m.n[0][pi], m.n[1][pi], m.n[2][pi]];
        let (b0, k) = (p.b0 as usize, p.k as usize);
        let nb = (k + RB - 1) / RB;
        let tb = &fl.tb[b0..b0 + nb];
        // g_k = (o - t_k) . N for the rows of the class, and the range they span. Row k is
        // coplanar with line l where g_k == a_l. The unused rows of the last block are NaN
        // here and in everything below, and so never the smallest, the largest or a match.
        if hks.len() < nb { hks.resize(nb, [0.0; RB]); sms.resize(nb, [0.0; RB]); }
        let (hks, sms) = (&mut hks[..nb], &mut sms[..nb]);
        let (mut mn, mut mx) = ([f64::MAX; RB], [f64::MIN; RB]);
        for (blk, hk) in tb.iter().zip(hks.iter_mut()) {
            for i in 0..RB {
                let v = h - (blk[0][i] * nv[0] + blk[1][i] * nv[1] + blk[2][i] * nv[2]);
                hk[i] = v;
                mn[i] = if v < mn[i] { v } else { mn[i] };
                mx[i] = if v > mx[i] { v } else { mx[i] };
            }
        }
        let (mut gmin, mut gmax) = (mn[0], mx[0]);
        for i in 1..RB { gmin = gmin.min(mn[i]); gmax = gmax.max(mx[i]); }
        // is any row in reach of the lines, which lie in a0..a1?
        let within = |hks: &[[f64; RB]], a0: f64, a1: f64| -> bool {
            let mut any = false;
            for hk in hks { for i in 0..RB { any |= (hk[i] >= a0 - TOLR) & (hk[i] <= a1 + TOLR); } }
            any
        };
        if !within(hks, m.a0[pi], m.a1[pi]) { continue; }
        if p.fi == NOT {
            fill(m, pi, h - gmax, h - gmin, tab, fl, ok, srex);
            if ST { fills += 1; lines += m.fl[m.pr[pi].fi as usize].nl as u64; }
            if !within(hks, m.a0[pi], m.a1[pi]) { continue; }
        }
        if ST { reach += 1; }
        let f = &m.fl[m.pr[pi].fi as usize];
        // The centre for row k and line l is s = b_l + s_k, with s_k = t_k . M - o . M.
        let om = dot(o, f.m);
        for (blk, sm) in tb.iter().zip(sms.iter_mut()) { for i in 0..RB { sm[i] = blk[0][i] * f.m[0] + blk[1][i] * f.m[1] + blk[2][i] * f.m[2] - om; } }
        let (c0, ids, m0) = (f.rex.max(5e-7), &fl.ids[b0..b0 + nb], matches);
        for j in f.l0 as usize..(f.l0 + f.nl) as usize {
            let (a, b, rf) = (m.la[j], m.lb[j], f.bq + m.ll[j]);
            if a < gmin - TOLR || a > gmax + TOLR { continue; }
            if recs.len() < n + nb * RB { recs.resize(n + nb * RB + 4096, (0, 0)); }
            for ((hk, sm), id) in hks.iter().zip(sms.iter()).zip(ids) {
                // A row is kept if it is coplanar with the line and the centre they meet at is
                // within the limits `entry` will apply (looser here).
                // A filter on (pair, row, line, centre) that needs nothing but those belongs
                // in this test: every candidate of the scan passes here, once per (row, line),
                // with the row `id[i]`, the line `m.ll[j]` of polygon `cls[p.c].hn`, the angle
                // `p.qi` and the centre at `sc` along the seed axis.
                let mut keep = [false; RB];
                for i in 0..RB {
                    let sc = b + sm[i];
                    let ab = sc.abs();
                    keep[i] = ((hk[i] - a).abs() < TOL) & !((ab < c0) | (ab > c1) | ((sc > i0) & (sc < i1)));
                }
                for i in 0..RB { recs[n] = (id[i], rf); n += keep[i] as usize; }
                if ST { for i in 0..RB { matches += ((hk[i] - a).abs() < TOL) as u64; } }
            }
            if ST { cmps += k as u64; }
        }
        if ST && matches > m0 { pm += 1; }
    }
    recs.truncate(n);
    if ST {
        st[NODES] += 1;
        st[VISITS] += m.pr.len() as u64;
        st[INRANGE] += nin as u64;
        st[REACH] += reach;
        st[FILLS] += fills;
        st[LINES] += lines;
        st[PMATCH] += pm;
        st[CMPS] += cmps;
        st[MATCHES] += matches;
        st[KEPT] += n as u64;
    }
}

/// Sort records by row number: two or three counting passes, or the library sort when few.
fn by_row(a: &mut Vec<(u32, u32)>, tmp: &mut Vec<(u32, u32)>, bits: u32) {
    if a.len() < 256 { a.sort_unstable_by_key(|x| x.0); return; }
    let passes = (bits + 10) / 11;
    let wb = (bits + passes - 1) / passes;
    let mask = (1u32 << wb) - 1;
    let mut cnt = [[0u32; 2048]; 3];
    for x in a.iter() { for p in 0..passes as usize { cnt[p][(x.0 >> (p as u32 * wb) & mask) as usize] += 1; } }
    tmp.clear();
    tmp.resize(a.len(), (0, 0));
    for p in 0..passes as usize {
        let c = &mut cnt[p];
        let mut s = 0;
        for v in c.iter_mut() { let t = *v; *v = s; s += t; }
        for x in a.iter() { let d = (x.0 >> (p as u32 * wb) & mask) as usize; tmp[c[d] as usize] = *x; c[d] += 1; }
        std::mem::swap(a, tmp);
    }
}

/// The records of a node, sorted by row, written out as `scan` leaves its candidates: (row, end
/// piece) pairs in order. A line's end pieces are in order already, and are copied `XW` at a
/// time whatever their number (most lines have fewer). A row with several lines has them
/// merged: sorted when they are few, else through a bitmap over the end pieces (`bits`, all
/// zero between calls, long enough for every polygon). `rows` counts the three kinds.
fn expand(recs: &[(u32, u32)], ok: &[SeedOk], tmp: &mut Vec<u32>, bits: &mut [u64], out: &mut Vec<(u32, u32)>, rows: &mut [u64; 3]) {
    // the end pieces of a record: the list they are in, where, how many
    let ents = |x: u32| -> (&[u32], usize, usize) { let (so, b) = (&ok[(x >> 28) as usize], (x & 0x0fff_ffff) as usize); (&so.ent, so.off[b] as usize, (so.off[b + 1] - so.off[b]) as usize) };
    // the pairs are written at `out[n]`
    let (mut n, mut i) = (0, 0);
    while i < recs.len() {
        let li = recs[i].0;
        let mut j = i + 1;
        while j < recs.len() && recs[j].0 == li { j += 1; }
        if j == i + 1 {
            let (ent, e0, len) = ents(recs[i].1);
            if out.len() < n + len + XW { out.resize(n + len + XW + 4096, (0, 0)); }
            let mut t = 0;
            loop {
                let src = &ent[e0 + t..e0 + t + XW];
                let dst = &mut out[n + t..n + t + XW];
                for x in 0..XW { dst[x] = (li, src[x]); }
                t += XW;
                if t >= len { break; }
            }
            n += len;
            rows[0] += 1;
        } else {
            let total: usize = recs[i..j].iter().map(|r| ents(r.1).2).sum();
            if out.len() < n + total { out.resize(n + total + 4096, (0, 0)); }
            if total <= 16 {
                tmp.clear();
                for r in &recs[i..j] { let (ent, e0, len) = ents(r.1); tmp.extend_from_slice(&ent[e0..e0 + len]); }
                tmp.sort_unstable();
                for (x, &e) in tmp.iter().enumerate() { out[n + x] = (li, e); }
                n += total;
                rows[1] += 1;
            } else {
                let (mut w0, mut w1) = (usize::MAX, 0);
                for r in &recs[i..j] {
                    let (ent, e0, len) = ents(r.1);
                    for &e in &ent[e0..e0 + len] { bits[(e >> 6) as usize] |= 1 << (e & 63); }
                    w0 = w0.min((ent[e0] >> 6) as usize);
                    w1 = w1.max((ent[e0 + len - 1] >> 6) as usize);
                }
                for w in w0..=w1 {
                    let mut b = bits[w];
                    bits[w] = 0;
                    while b != 0 { out[n] = (li, (w as u32) << 6 | b.trailing_zeros()); n += 1; b &= b - 1; }
                }
                rows[2] += 1;
            }
        }
        i = j;
    }
    out.truncate(n);
}

/// The scan of table `kind` (1: all links, 1 + j: compound level j) at the chain node with open
/// face frame `w` and polygon `n`, through memo node `mi`. Leaves in `out` what `scan` would:
/// the sorted (row, end piece) pairs.
pub fn mscan(ctx: &mut Ctx, mi: usize, kind: usize, w: &Xf, n: usize, out: &mut Vec<(u32, u32)>) {
    let tab = ctx.tab;
    let (fl, pt) = table(tab, kind, n);
    let t0 = ctx.watch.then(Instant::now);
    let wi = w.inv();
    let (o, u) = (wi.t, mv(&wi.r, ctx.u));
    let e = &mut ctx.eng;
    let j = kind - 1;
    if e.nodes[mi].memos.len() <= j { e.nodes[mi].memos.resize_with(j + 1, Memo::default); }
    let mut m = std::mem::take(&mut e.nodes[mi].memos[j]);
    if !m.built {
        if e.stat { build::<true>(&mut m, tab, fl, pt, u, &ctx.scos, &e.ok, &e.sabs, &mut e.qs, &mut e.pts, &mut e.st); }
        else { build::<false>(&mut m, tab, fl, pt, u, &ctx.scos, &e.ok, &e.sabs, &mut e.qs, &mut e.pts, &mut e.st); }
    } else if e.check {
        assert!(dist(u, m.u) < 1e-6, "scan engine: a memo node is shared by chain nodes with different rotations");
    }
    out.clear();
    e.recs.clear();
    let t1 = e.stat.then(Instant::now);
    if e.stat { node::<true>(&mut m, tab, fl, &e.ok, &ctx.srex, o, ctx.maxrad, ctx.inside, &mut e.hb, &mut e.ix, &mut e.hk, &mut e.sm, &mut e.recs, &mut e.st); }
    else { node::<false>(&mut m, tab, fl, &e.ok, &ctx.srex, o, ctx.maxrad, ctx.inside, &mut e.hb, &mut e.ix, &mut e.hk, &mut e.sm, &mut e.recs, &mut e.st); }
    let t2 = e.stat.then(Instant::now);
    by_row(&mut e.recs, &mut e.rtmp, fl.rbits);
    let t3 = e.stat.then(Instant::now);
    let mut rows = [0u64; 3];
    expand(&e.recs, &e.ok, &mut e.etmp, &mut e.bits, out, &mut rows);
    if let (Some(t1), Some(t2), Some(t3)) = (t1, t2, t3) {
        e.st[NS_NODE] += (t2 - t1).as_nanos() as u64;
        e.st[NS_SORT] += (t3 - t2).as_nanos() as u64;
        e.st[NS_EXP] += t3.elapsed().as_nanos() as u64;
        e.st[CANDS] += out.len() as u64;
        for x in 0..3 { e.st[ROW1 + x] += rows[x]; }
    }
    e.nodes[mi].memos[j] = m;
    ctx.tests += pt.n as u64;
    ctx.st.tests += pt.n as u64;
    ctx.st.calls += 1;
    if ctx.st.calls & 0xff == 0 { ctx.st.flush(); }
    if let Some(t) = t0 { ctx.st.scan_ns += t.elapsed().as_nanos() as u64; }
    if ctx.eng.check { check(ctx, w, n, kind, out); }
}

/// SCAN_CHECK: the same scan by `scan`, and every candidate only one of the two has. One that
/// fails `entry`'s exact angle and coplanarity tests sat on a loose tolerance and is of no
/// consequence; one that passes them is an error.
fn check(ctx: &mut Ctx, w: &Xf, n: usize, kind: usize, new: &[(u32, u32)]) {
    let mut old = std::mem::take(&mut ctx.eng.old);
    crate::scan(ctx, w, n, kind, &mut old);
    ctx.eng.st[CHK] += 1;
    if old != new {
        let (mut i, mut j) = (0, 0);
        while i < old.len() || j < new.len() {
            let (c, which) = if j == new.len() || (i < old.len() && old[i] < new[j]) { i += 1; (old[i - 1], "the old scan") }
                else if i == old.len() || new[j] < old[i] { j += 1; (new[j - 1], "the engine") }
                else { i += 1; j += 1; continue; };
            let bad = exact(ctx, w, n, kind, c);
            ctx.eng.st[if bad { CHK_BAD } else { CHK_EDGE }] += 1;
            if ctx.eng.st[CHK_BAD] + ctx.eng.st[CHK_EDGE] <= 40 {
                eprintln!("scan check: table {} polygon {} row {} end piece {} only from {}{}", kind, n, c.0, c.1, which, if bad { ": PASSES THE EXACT TESTS" } else { " (fails the exact tests)" });
            }
        }
    }
    ctx.eng.old = old;
}

/// `entry`'s angle and coplanarity tests for one candidate, on the frames the search would build.
fn exact(ctx: &Ctx, w: &Xf, n: usize, kind: usize, c: (u32, u32)) -> bool {
    let tab = ctx.tab;
    let (w2, hn) = if kind < 2 {
        let l = &(if kind == 0 { &tab.thru } else { &tab.links })[n][c.0 as usize];
        (w.mul(&l.exit), l.hn)
    } else {
        let j = kind - 1;
        let row = &tab.at[kind - 2].rows[n][c.0 as usize * (j + 1)..][..j + 1];
        let l = &tab.links[n][row[0] as usize];
        let (mut x, mut hn) = (w.mul(&l.exit), l.hn);
        for &t in &row[1..] { let l = &tab.thru[hn][t as usize]; x = x.mul(&l.exit); hn = l.hn; }
        (x, hn)
    };
    let wi = w2.inv();
    let (o, u) = (wi.t, mv(&wi.r, ctx.u));
    let e = &tab.ax[hn][c.1 as usize];
    let cs = dot(u, e.w);
    if !tab.cosset.iter().any(|x| (x - cs.abs()).abs() < 1e-7) { return false; }
    dot(sub(e.p, o), cross(u, e.w)).abs() <= 1e-7
}
