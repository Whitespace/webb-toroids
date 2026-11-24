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
//!   at an allowed angle to `u`. Grid cells are tested against their own radius, the directions
//!   of the opened cells in blocks.
//! - the memo, once per (set of nodes, table): for every (rotation class, end direction) pair at
//!   an allowed angle that this seed can use at all, the plane normal N and a range for o . N
//!   outside which the pair has no match. The rest of a pair is worked out when a node first
//!   falls inside its range, and kept.
//! - the node pass, once per node: one vector pass over the pairs, then the rows and lines of
//!   the few pairs in range.
//!
//! With `o` a point of the seed axis in the node frame, r the rotation of a class and t_k the
//! translation of its row k, wd an end axis direction in the exit frame and lp_l a point of its
//! line l, `ul = r^T u`, `nn = ul x wd`:
//!
//!     coplanar:                    o . N  ==  a_l + t_k . N       N = r nn,  a_l = lp_l . nn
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
/// a memo pair whose rows and lines are not worked out yet
const NOT: u32 = u32::MAX;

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
/// that holds the translations of its rows, exit polygon, first row.
struct Cls { r: M3, tc: V3, rho: f64, hn: u32, r0: u32 }
/// A row of a class: translation, and its number in the table's list (link or compound row).
struct Row { t: V3, id: u32 }

/// What the engine reads from one table (a kind and a polygon), in flat arrays: the classes
/// (one more at the end closes the last one's rows), the rows class by class, and per grid cell
/// a single-precision centre `cc` and its own radius `crad` (every direction in the cell is
/// within that chord of the centre).
#[derive(Default)]
pub struct Flat {
    cls: Vec<Cls>, rows: Vec<Row>,
    cc: [Vec<f32>; 3], crad: Vec<f32>,
    /// the directions of a table without a grid (a grid has its own copy)
    p: Vec<[[f32; W]; 3]>,
    /// bits a row number takes
    rbits: u32,
}

impl Flat {
    pub fn new(classes: &[RotClass], pt: &Points) -> Flat {
        let mut f = Flat::default();
        for c in classes {
            let mut tc = [0.0; 3];
            for t in &c.t { tc = add(tc, scale(*t, 1.0 / c.t.len() as f64)); }
            // rounded up
            let rho = c.t.iter().map(|t| dist(*t, tc)).fold(0.0, f64::max) * (1.0 + 1e-9) + 1e-12;
            f.cls.push(Cls { r: c.r, tc, rho, hn: c.hn as u32, r0: f.rows.len() as u32 });
            for (k, &li) in c.links.iter().enumerate() { f.rows.push(Row { t: c.t[k], id: li }); }
        }
        f.cls.push(Cls { r: IDENT, tc: [0.0; 3], rho: 0.0, hn: 0, r0: f.rows.len() as u32 });
        f.rbits = 32 - (f.rows.iter().map(|r| r.id).max().unwrap_or(0) | 1).leading_zeros();
        match &pt.grid {
            Some(g) => {
                for a in 0..3 { f.cc[a] = g.c[a].iter().map(|x| *x as f32).collect(); }
                f.crad = vec![0.0; g.c[0].len()];
                for ce in 0..g.n {
                    let c = [g.c[0][ce], g.c[1][ce], g.c[2][ce]];
                    let mut r: f64 = 0.0;
                    for pi in g.start[ce] as usize..g.start[ce + 1] as usize { r = r.max(dist([pt.w[0][pi], pt.w[1][pi], pt.w[2][pi]], c)); }
                    f.crad[ce] = (r * 1.00001 + 1e-7) as f32;
                }
            }
            None => f.p = blocks(pt.n, |k| [pt.w[0][k], pt.w[1][k], pt.w[2][k]]),
        }
        f
    }
    pub fn bytes(&self) -> usize {
        self.cls.capacity() * std::mem::size_of::<Cls>() + self.rows.capacity() * std::mem::size_of::<Row>() + self.crad.capacity() * 4
            + self.cc.iter().map(|v| v.capacity() * 4).sum::<usize>() + self.p.capacity() * 12 * W
    }
}

/// What one seed can use behind one polygon. An end piece counts at angle i (an entry of
/// `scos`) if it has an axis order that some recipe accepts there and passes the seed-ordering
/// rule: the two conditions of `scan` that depend on the seed and the end piece only.
/// `ent[off[i * nl + l]..off[i * nl + l + 1]]` are those end pieces on axis line l, in table
/// order. For direction d at angle i, bit i of `dmask[d]` says whether it has any, and the
/// sphere `lc[i * nd + d]`, `lr[i * nd + d]` holds the points lp of its lines that have.
#[derive(Default)]
struct SeedOk { dmask: Vec<u32>, off: Vec<u32>, ent: Vec<u32>, nl: usize, nd: usize, lc: Vec<V3>, lr: Vec<f64> }

/// A memo pair: class `c`, end direction `d`, angle `qi`, exit polygon `hn`. The rest is
/// worked out by `fill` when a node first falls in the pair's range (`tn0 == NOT` until then):
/// the class's rows `r0..r0 + k` and their t_k . N at `tn[tn0..]` (a block padded to `W`), all
/// within `tlo..thi`; the lines of use at `la`, `lb`, `ll[l0..l0 + nl]`; M; and the smallest
/// centre distance the seed allows at this angle.
struct Pair { c: u32, d: u32, qi: u8, hn: u8, tn0: u32, k: u32, r0: u32, l0: u32, nl: u32, tlo: f64, thi: f64, m: V3, rex: f64 }

/// One table as seen from one seed axis direction `u`: the (class, direction) pairs at an
/// allowed angle that the seed can use. Per pair, in columns padded to `W`: the normal N of
/// the plane through the seed axis direction and the end axis direction, and a range `lo..hi`
/// of h = o . N outside which no row and line of the pair are coplanar with the seed axis
/// (from the two spheres at first, exact once the pair is filled).
#[derive(Default)]
pub struct Memo { built: bool, u: V3, n: [Vec<f64>; 3], lo: Vec<f64>, hi: Vec<f64>, pr: Vec<Pair>, tn: Vec<f64>, la: Vec<f64>, lb: Vec<f64>, ll: Vec<u32> }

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
const ROWS: usize = 24;
const LINES: usize = 25;
const NST: usize = 26;
static G_ST: [AtomicU64; NST] = [const { AtomicU64::new(0) }; NST];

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
    recs: Vec<(u32, u32)>,
    rtmp: Vec<(u32, u32)>,
    etmp: Vec<u32>,
    old: Vec<(u32, u32)>,
    st: [u64; NST],
}

impl Eng {
    pub fn new(on: bool) -> Eng {
        let check = std::env::var("SCAN_CHECK").is_ok();
        Eng { on, stat: std::env::var("SCANSTAT").is_ok() || check, check, ok: Vec::new(), sabs: Vec::new(), nodes: Vec::new(), top: 0, qs: Vec::new(), pts: Vec::new(), hb: Vec::new(), ix: Vec::new(),
            recs: Vec::new(), rtmp: Vec::new(), etmp: Vec::new(), old: Vec::new(), st: [0; NST] }
    }

    /// Per seed: which end pieces it can use at which of its angles.
    pub fn seed(&mut self, tab: &Tables, scos: &[f64], sqm: &[u8], ordered: bool, seed: usize) {
        if !self.on { return; }
        // the angle index must fit the masks, and a (polygon, angle, line) the 32 bits of a
        // record (`node`); no job comes near either limit (17 angles at most)
        if scos.len() > 32 || tab.ud.len() > 16 || tab.ud.iter().any(|ud| scos.len() * ud.lp.len() >= 1 << 28) { self.on = false; return; }
        self.sabs.clear();
        for c in scos { let a = c.abs() as f32; if !self.sabs.contains(&a) { self.sabs.push(a); } }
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
            for i in 0..scos.len() {
                for d in 0..nd {
                    let ls: Vec<V3> = (ud.lstart[d] as usize..ud.lstart[d + 1] as usize).filter(|l| so.off[i * nl + l] < so.off[i * nl + l + 1]).map(|l| ud.lp[l]).collect();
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

/// The lines of SCANSTAT and SCAN_CHECK for the end of a run.
pub fn report() -> Vec<String> {
    let g = |k: usize| G_ST[k].load(Ordering::Relaxed);
    let s = |k: usize| g(k) as f64 / 1e9;
    let mut out = Vec::new();
    if std::env::var("SCANSTAT").is_ok() && g(NODES) > 0 {
        out.push(format!("scan: classes {} memos {} node scans {}", g(TREES), g(MEMOS), g(NODES)));
        out.push(format!("scan: direction pass {:.2}s: cells {} opened {} directions tested {} near an allowed angle {}", s(NS_DIR), g(CELLS), g(OPENED), g(POINTS), g(NEAR)));
        out.push(format!("scan: memo build {:.2}s: pairs at an allowed angle {} of no use to the seed {} kept {}", s(NS_MEMO), g(ANGLE), g(UNUS), g(PAIRS)));
        out.push(format!("scan: node pass {:.2}s: pairs {} skipped by range {} filled {} (rows {} lines {}) line comparisons {} matches {} in range {} candidates {}", s(NS_NODE), g(VISITS), g(VISITS) - g(INRANGE), g(FILLS), g(ROWS), g(LINES), g(CMPS), g(MATCHES), g(KEPT), g(CANDS)));
        out.push(format!("scan: sort and expand {:.2}s", s(NS_SORT)));
    }
    if std::env::var("SCAN_CHECK").is_ok() {
        out.push(format!("scan check: {} node scans compared with the old scan, {} candidates differ at a loose tolerance, {} differ and pass the exact tests", g(CHK), g(CHK_EDGE), g(CHK_BAD)));
    }
    out
}

fn table(tab: &Tables, kind: usize, n: usize) -> (&Flat, &Points) {
    if kind < 2 { (&tab.fl[kind][n], &tab.pt[kind][n]) } else { let c = &tab.at[kind - 2]; (&c.fl[n], &c.pt[n]) }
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
    m.pr.clear();
    m.tn.clear();
    m.la.clear();
    m.lb.clear();
    m.ll.clear();
    qs.clear();
    pts.clear();
    // The direction pass, in single precision: which merged directions are within 2e-5 of an
    // allowed |cos| (the exact test follows per pair, as in `scan`). First the blocks to look at.
    let uf = [u[0] as f32, u[1] as f32, u[2] as f32];
    let p = match &pt.grid { Some(g) => &g.p, None => &fl.p };
    if let Some(g) = &pt.grid {
        // A cell can hold such a direction only if its centre is that near an allowed |cos|, give
        // or take what a step of the cell's radius r can change: for unit x, c and u with
        // |x - c| <= r, |u.x - u.c| <= r sqrt(1 - (u.c)^2) + r^2 / 2. The 2e-6 under the root and
        // the 2.5e-5 cover the 2e-5 above and single-precision rounding on both sides.
        let mut nextq = 0;
        for (ci, (((x, y), z), r)) in fl.cc[0].chunks_exact(W).zip(fl.cc[1].chunks_exact(W)).zip(fl.cc[2].chunks_exact(W)).zip(fl.crad.chunks_exact(W)).enumerate() {
            let mut c = [0f32; W];
            for i in 0..W { c[i] = uf[0] * x[i] + uf[1] * y[i] + uf[2] * z[i]; }
            let mut d = [f32::MAX; W];
            for s in sabs { for i in 0..W { let e = (c[i].abs() - s).abs(); d[i] = if e < d[i] { e } else { d[i] }; } }
            let mut open = [false; W];
            for i in 0..W { open[i] = d[i] <= r[i] * ((1.0 - c[i] * c[i]).max(0.0) + 2e-6).sqrt() + 0.5 * r[i] * r[i] + 2.5e-5; }
            let mut any = false;
            for i in 0..W { any |= open[i]; }
            if !any { continue; }
            for i in 0..W {
                let ce = ci * W + i;
                if !open[i] || ce >= g.n { continue; }
                let (a, b) = (g.start[ce] as usize, g.start[ce + 1] as usize);
                if a == b { continue; }
                if ST { st[OPENED] += 1; }
                // whole blocks, each once: a block can straddle two cells
                let q1 = (b - 1) / W;
                for q in (a / W).max(nextq)..=q1 { qs.push(q as u32); }
                nextq = nextq.max(q1 + 1);
            }
        }
        if ST { st[CELLS] += g.n as u64; }
    } else { qs.extend(0..p.len() as u32); }
    for &q in qs.iter() {
        let b = &p[q as usize];
        let mut a = [0f32; W];
        for i in 0..W { a[i] = (uf[0] * b[0][i] + uf[1] * b[1][i] + uf[2] * b[2][i]).abs(); }
        let mut d = [f32::MAX; W];
        for s in sabs { for i in 0..W { let e = (a[i] - s).abs(); d[i] = if e < d[i] { e } else { d[i] }; } }
        let mut any = false;
        for i in 0..W { any |= d[i] < 2e-5; }
        if any { for i in 0..W { if d[i] < 2e-5 && q as usize * W + i < pt.n { pts.push(q * W as u32 + i as u32); } } }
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
            // h = o . N = a_l + t_k . N at a match: within the two radii of this, and a hair
            // more than the 1e-5 of the test
            let (mid, rad) = (dot(cl.tc, nv) + dot(so.lc[qi * so.nd + d], nn), (cl.rho + so.lr[qi * so.nd + d]) * dot(nn, nn).sqrt() * 1.0000001 + 1.0001e-5);
            for a in 0..3 { m.n[a].push(nv[a]); }
            m.lo.push(mid - rad);
            m.hi.push(mid + rad);
            m.pr.push(Pair { c, d: d as u32, qi: qi as u8, hn: hn as u8, tn0: NOT, k: 0, r0: 0, l0: 0, nl: 0, tlo: 0.0, thi: 0.0, m: [0.0; 3], rex: 0.0 });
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

/// The rest of pair `pi`, when a node first falls in its range: the rows' t_k . N, the lines
/// of use with a_l and b_l, M, and the exact range of h in place of the one from the spheres.
#[cfg_attr(feature = "prof", inline(never))]
fn fill(m: &mut Memo, pi: usize, tab: &Tables, fl: &Flat, ok: &[SeedOk], srex: &[f64]) {
    let (c, d, qi) = (m.pr[pi].c as usize, m.pr[pi].d as usize, m.pr[pi].qi as usize);
    let (cl, u) = (&fl.cls[c], m.u);
    let (r, hn) = (&cl.r, cl.hn as usize);
    let ul = [u[0] * r[0][0] + u[1] * r[1][0] + u[2] * r[2][0], u[0] * r[0][1] + u[1] * r[1][1] + u[2] * r[2][1], u[0] * r[0][2] + u[1] * r[1][2] + u[2] * r[2][2]];
    let ud = &tab.ud[hn];
    let wd = [ud.w[0][d], ud.w[1][d], ud.w[2][d]];
    let nn = cross(ul, wd);
    let nn2 = dot(nn, nn);
    let nv = [m.n[0][pi], m.n[1][pi], m.n[2][pi]];
    let (ra, rb, tn0, l0) = (cl.r0 as usize, fl.cls[c + 1].r0 as usize, m.tn.len(), m.la.len());
    let (mut tlo, mut thi) = (f64::MAX, f64::MIN);
    for row in &fl.rows[ra..rb] {
        let v = row.t[0] * nv[0] + row.t[1] * nv[1] + row.t[2] * nv[2];
        tlo = tlo.min(v);
        thi = thi.max(v);
        m.tn.push(v);
    }
    m.tn.resize((m.tn.len() + W - 1) / W * W, 1e300);
    let (so, lx) = (&ok[hn], &tab.lxw[hn]);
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
    m.lo[pi] = alo + tlo - 1.0001e-5;
    m.hi[pi] = ahi + thi + 1.0001e-5;
    let nl = (m.la.len() - l0) as u32;
    let p = &mut m.pr[pi];
    (p.tn0, p.k, p.r0, p.l0, p.nl, p.tlo, p.thi) = (tn0 as u32, (rb - ra) as u32, ra as u32, l0 as u32, nl, tlo, thi);
    p.m = scale(mv(r, cross(wd, nn)), 1.0 / nn2);
    p.rex = srex[qi] - 2e-6;
}

/// One node against a memo. `o` is the node's point of the seed axis. Leaves in `recs` one
/// record per (row, line) that is coplanar with the seed axis and meets it within the limits:
/// the row's number, and where the line's end pieces of use are (polygon, then the index into
/// `SeedOk::off`).
#[cfg_attr(feature = "prof", inline(never))]
fn node<const ST: bool>(m: &mut Memo, tab: &Tables, fl: &Flat, ok: &[SeedOk], srex: &[f64], o: V3, maxrad: f64, inside: (f64, f64), hb: &mut Vec<f64>, ix: &mut Vec<u32>, recs: &mut Vec<(u32, u32)>, st: &mut [u64; NST]) {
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
    let (mut cmps, mut matches) = (0u64, 0u64);
    let n0 = recs.len();
    for &pi in &ix[..nin] {
        let (pi, h) = (pi as usize, hb[pi as usize]);
        if m.pr[pi].tn0 == NOT {
            fill(m, pi, tab, fl, ok, srex);
            if ST { st[FILLS] += 1; st[ROWS] += m.pr[pi].k as u64; st[LINES] += m.pr[pi].nl as u64; }
            if h < m.lo[pi] || h > m.hi[pi] { continue; }
        }
        let p = &m.pr[pi];
        let tn = &m.tn[p.tn0 as usize..p.tn0 as usize + (p.k as usize + W - 1) / W * W];
        let bq = ((p.hn as u32) << 28) + p.qi as u32 * ok[p.hn as usize].nl as u32;
        for j in p.l0 as usize..(p.l0 + p.nl) as usize {
            // coplanar with line j: t_k . N == g
            let g = h - m.la[j];
            if g < p.tlo - 1.0001e-5 || g > p.thi + 1.0001e-5 { continue; }
            if ST { cmps += p.k as u64; }
            for (ci, ch) in tn.chunks_exact(W).enumerate() {
                let mut any = false;
                for i in 0..W { any |= (ch[i] - g).abs() < 1e-5; }
                if !any { continue; }
                for i in 0..W {
                    if !((ch[i] - g).abs() < 1e-5) { continue; }
                    // row k of the class and line j of the direction are coplanar with the seed
                    // axis; the centre they meet at must be within the limits `entry` will apply
                    // (looser here)
                    let row = &fl.rows[p.r0 as usize + ci * W + i];
                    let sc = m.lb[j] - (dot(o, p.m) - dot(row.t, p.m));
                    if ST { matches += 1; }
                    if sc.abs() < p.rex || sc.abs() < 5e-7 || sc.abs() > maxrad + 1e-6 || (sc > inside.0 + 1e-6 && sc < inside.1 - 1e-6) { continue; }
                    // A filter on (pair, row, line, centre) that needs nothing but those belongs
                    // here: every candidate of the scan passes this point, once per (row, line).
                    recs.push((row.id, bq + m.ll[j]));
                }
            }
        }
    }
    if ST {
        st[NODES] += 1;
        st[VISITS] += m.pr.len() as u64;
        st[INRANGE] += nin as u64;
        st[CMPS] += cmps;
        st[MATCHES] += matches;
        st[KEPT] += (recs.len() - n0) as u64;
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
/// piece) pairs in order. A line's end pieces are in order already; a row with several lines
/// has them merged.
fn expand(recs: &[(u32, u32)], ok: &[SeedOk], tmp: &mut Vec<u32>, out: &mut Vec<(u32, u32)>) {
    let ents = |x: u32| -> &[u32] { let (so, b) = (&ok[(x >> 28) as usize], (x & 0x0fff_ffff) as usize); &so.ent[so.off[b] as usize..so.off[b + 1] as usize] };
    let mut i = 0;
    while i < recs.len() {
        let li = recs[i].0;
        if i + 1 == recs.len() || recs[i + 1].0 != li {
            for &e in ents(recs[i].1) { out.push((li, e)); }
            i += 1;
            continue;
        }
        tmp.clear();
        while i < recs.len() && recs[i].0 == li { tmp.extend_from_slice(ents(recs[i].1)); i += 1; }
        tmp.sort_unstable();
        for &e in tmp.iter() { out.push((li, e)); }
    }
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
    if e.stat { node::<true>(&mut m, tab, fl, &e.ok, &ctx.srex, o, ctx.maxrad, ctx.inside, &mut e.hb, &mut e.ix, &mut e.recs, &mut e.st); }
    else { node::<false>(&mut m, tab, fl, &e.ok, &ctx.srex, o, ctx.maxrad, ctx.inside, &mut e.hb, &mut e.ix, &mut e.recs, &mut e.st); }
    let t2 = e.stat.then(Instant::now);
    by_row(&mut e.recs, &mut e.rtmp, fl.rbits);
    expand(&e.recs, &e.ok, &mut e.etmp, out);
    if let (Some(t1), Some(t2)) = (t1, t2) {
        e.st[NS_NODE] += (t2 - t1).as_nanos() as u64;
        e.st[NS_SORT] += t2.elapsed().as_nanos() as u64;
        e.st[CANDS] += out.len() as u64;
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
