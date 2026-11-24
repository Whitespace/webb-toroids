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
//!   of the opened cells in fixed-width chunks.
//! - the memo, once per (set of nodes, table): for every (rotation class, end direction) pair at
//!   an allowed angle that this seed can use at all, what does not depend on where the node is.
//! - the node pass, once per node: one vector pass over the pairs, then the sums of the few
//!   pairs that can hold a match.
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

/// What the engine reads from one table (a kind and a polygon), in flat arrays. Class c has
/// rotation `cr[c]`, exit polygon `chn[c]` and rows `r0[c]..r0[c + 1]`; a row has its number in
/// the table's list (`rid`) and its translation (`t`). A grid cell has a single-precision
/// centre `cc` and its own radius `crad`: every direction in it is within that chord of the
/// centre.
#[derive(Default)]
pub struct Flat {
    cr: Vec<M3>, chn: Vec<u32>, r0: Vec<u32>,
    rid: Vec<u32>, t: [Vec<f64>; 3],
    cc: [Vec<f32>; 3], crad: Vec<f32>,
    /// single-precision directions of a table without a grid (a grid has its own copy)
    p: [Vec<f32>; 3],
}

impl Flat {
    pub fn new(classes: &[RotClass], pt: &Points) -> Flat {
        let mut f = Flat::default();
        f.r0.push(0);
        for c in classes {
            f.cr.push(c.r);
            f.chn.push(c.hn as u32);
            for (k, &li) in c.links.iter().enumerate() { f.rid.push(li); for a in 0..3 { f.t[a].push(c.t[k][a]); } }
            f.r0.push(f.rid.len() as u32);
        }
        match &pt.grid {
            Some(g) => {
                for a in 0..3 { f.cc[a] = g.c[a].iter().map(|x| *x as f32).collect(); }
                f.crad = vec![0.0; g.c[0].len()];
                for ce in 0..g.n {
                    let c = [g.c[0][ce], g.c[1][ce], g.c[2][ce]];
                    let mut r: f64 = 0.0;
                    for pi in g.start[ce] as usize..g.start[ce + 1] as usize { r = r.max(dist([pt.w[0][pi], pt.w[1][pi], pt.w[2][pi]], c)); }
                    // rounded up
                    f.crad[ce] = (r * 1.00001 + 1e-7) as f32;
                }
            }
            None => for a in 0..3 { f.p[a] = pt.w[a].iter().map(|x| *x as f32).collect(); },
        }
        f
    }
    pub fn bytes(&self) -> usize {
        self.cr.capacity() * 72 + (self.chn.capacity() + self.r0.capacity() + self.rid.capacity() + self.crad.capacity()) * 4
            + self.t.iter().map(|v| v.capacity() * 8).sum::<usize>() + self.cc.iter().chain(&self.p).map(|v| v.capacity() * 4).sum::<usize>()
    }
}

/// What one seed can use behind one polygon. An end piece counts at angle i (an entry of
/// `scos`) if it has an axis order that some recipe accepts there and passes the seed-ordering
/// rule: the two conditions of `scan` that depend on the seed and the end piece only.
/// `ent[off[i * nl + l]..off[i * nl + l + 1]]` are those end pieces on axis line l, in table
/// order; bit i of `dmask[d]` says whether direction d has any.
#[derive(Default)]
struct SeedOk { dmask: Vec<u32>, off: Vec<u32>, ent: Vec<u32>, nl: usize }

/// The part of a memo pair that only a match reads: M, the smallest centre distance the seed
/// allows at this angle, where the pair's sums, rows and lines are, its exit polygon and angle.
struct Pair { m: V3, rex: f64, s0: u32, ns: u32, r0: u32, k: u32, l0: u32, hn: u8, qi: u8 }

/// One table as seen from one seed axis direction `u`: the (class, direction) pairs at an
/// allowed angle that the seed can use. Per pair, in columns padded to `W`: the normal N of
/// the plane through the seed axis direction and the end axis direction, and the range
/// `lo..hi` of h = o . N outside which no row and line of the pair are coplanar with the seed
/// axis. `sums[s0..s0 + ns]` are the pair's a_l + t_k . N, line by line (a block padded to
/// `W`), `lb` and `ll` its lines' b_l and line numbers.
#[derive(Default)]
pub struct Memo { built: bool, u: V3, n: [Vec<f64>; 3], lo: Vec<f64>, hi: Vec<f64>, pr: Vec<Pair>, sums: Vec<f64>, lb: Vec<f64>, ll: Vec<u32> }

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
const SUMS: usize = 10;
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
const NST: usize = 24;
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
    pts: Vec<u32>,
    tmp: Vec<f64>,
    hb: Vec<f64>,
    ix: Vec<u32>,
    old: Vec<(u32, u32)>,
    st: [u64; NST],
}

impl Eng {
    pub fn new(on: bool) -> Eng {
        let check = std::env::var("SCAN_CHECK").is_ok();
        Eng { on, stat: std::env::var("SCANSTAT").is_ok() || check, check, ok: Vec::new(), sabs: Vec::new(), nodes: Vec::new(), top: 0, pts: Vec::new(), tmp: Vec::new(), hb: Vec::new(), ix: Vec::new(), old: Vec::new(), st: [0; NST] }
    }

    /// Per seed: which end pieces it can use at which of its angles.
    pub fn seed(&mut self, tab: &Tables, scos: &[f64], sqm: &[u8], ordered: bool, seed: usize) {
        if !self.on { return; }
        // the angle index must fit the masks; no seed comes near (17 angles at most)
        if scos.len() > 32 { self.on = false; return; }
        self.sabs.clear();
        for c in scos { let a = c.abs() as f32; if !self.sabs.contains(&a) { self.sabs.push(a); } }
        self.ok = tab.ud.iter().map(|ud| {
            let nl = ud.lp.len();
            let mut so = SeedOk { dmask: vec![0; ud.n], off: Vec::with_capacity(scos.len() * nl + 1), ent: Vec::new(), nl };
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
            for d in 0..ud.n {
                for l in ud.lstart[d] as usize..ud.lstart[d + 1] as usize {
                    for i in 0..scos.len() { if so.off[i * nl + l] < so.off[i * nl + l + 1] { so.dmask[d] |= 1 << i; } }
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
        out.push(format!("scan: memo build {:.2}s: pairs at an allowed angle {} of no use to the seed {} built {} sums {}", s(NS_MEMO), g(ANGLE), g(UNUS), g(PAIRS), g(SUMS)));
        out.push(format!("scan: node pass {:.2}s: pairs {} skipped by range {} line comparisons {} matches {} in range {} candidates {}", s(NS_NODE), g(VISITS), g(VISITS) - g(INRANGE), g(CMPS), g(MATCHES), g(KEPT), g(CANDS)));
        out.push(format!("scan: sort {:.2}s", s(NS_SORT)));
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
fn build<const ST: bool>(m: &mut Memo, tab: &Tables, fl: &Flat, pt: &Points, u: V3, scos: &[f64], srex: &[f64], ok: &[SeedOk], sabs: &[f32], pts: &mut Vec<u32>, tmp: &mut Vec<f64>, st: &mut [u64; NST]) {
    let t0 = ST.then(Instant::now);
    m.built = true;
    m.u = u;
    for a in 0..3 { m.n[a].clear(); }
    m.lo.clear();
    m.hi.clear();
    m.pr.clear();
    m.sums.clear();
    m.lb.clear();
    m.ll.clear();
    pts.clear();
    // The direction pass, in single precision: which merged directions are within 2e-5 of an
    // allowed |cos| (the exact test follows per pair, as in `scan`).
    let uf = [u[0] as f32, u[1] as f32, u[2] as f32];
    let [px, py, pz] = match &pt.grid { Some(g) => &g.p, None => &fl.p };
    let chunk = |q: usize, pts: &mut Vec<u32>| {
        let (x, y, z) = (&px[q * W..q * W + W], &py[q * W..q * W + W], &pz[q * W..q * W + W]);
        let mut a = [0f32; W];
        for i in 0..W { a[i] = (uf[0] * x[i] + uf[1] * y[i] + uf[2] * z[i]).abs(); }
        let mut d = [f32::MAX; W];
        for s in sabs { for i in 0..W { let e = (a[i] - s).abs(); d[i] = if e < d[i] { e } else { d[i] }; } }
        let mut any = false;
        for i in 0..W { any |= d[i] < 2e-5; }
        if any { for i in 0..W { if d[i] < 2e-5 && q * W + i < pt.n { pts.push((q * W + i) as u32); } } }
    };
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
                // whole chunks, each once: a chunk can straddle two cells
                let q1 = (b - 1) / W;
                for q in (a / W).max(nextq)..=q1 { chunk(q, pts); if ST { st[POINTS] += W as u64; } }
                nextq = nextq.max(q1 + 1);
            }
        }
        if ST { st[CELLS] += g.n as u64; }
    } else {
        for q in 0..px.len() / W { chunk(q, pts); }
        if ST { st[POINTS] += px.len() as u64; }
    }
    let t1 = ST.then(Instant::now);
    // The pairs behind those directions.
    for &pi in pts.iter() {
        let pi = pi as usize;
        for &(c, d) in &pt.mem[pt.start[pi] as usize..pt.start[pi + 1] as usize] {
            let (c, d) = (c as usize, d as usize);
            let r = &fl.cr[c];
            // the seed axis direction in the exit frame: transpose(r) * u
            let ul = [u[0] * r[0][0] + u[1] * r[1][0] + u[2] * r[2][0], u[0] * r[0][1] + u[1] * r[1][1] + u[2] * r[2][1], u[0] * r[0][2] + u[1] * r[1][2] + u[2] * r[2][2]];
            let hn = fl.chn[c] as usize;
            let ud = &tab.ud[hn];
            let wd = [ud.w[0][d], ud.w[1][d], ud.w[2][d]];
            let cs = dot(ul, wd);
            let qi = match scos.iter().position(|c| (c - cs).abs() < 1e-6) { Some(i) => i, None => continue };
            if ST { st[ANGLE] += 1; }
            // no end piece with this axis direction is of use to this seed at this angle
            let so = &ok[hn];
            if so.dmask[d] >> qi & 1 == 0 { if ST { st[UNUS] += 1; } continue; }
            let nn = cross(ul, wd);
            let nn2 = dot(nn, nn);
            let nv = mv(r, nn);
            let (ra, rb) = (fl.r0[c] as usize, fl.r0[c + 1] as usize);
            tmp.clear();
            let (mut tlo, mut thi) = (f64::MAX, f64::MIN);
            for ((x, y), z) in fl.t[0][ra..rb].iter().zip(&fl.t[1][ra..rb]).zip(&fl.t[2][ra..rb]) {
                let v = x * nv[0] + y * nv[1] + z * nv[2];
                tlo = tlo.min(v);
                thi = thi.max(v);
                tmp.push(v);
            }
            let (s0, l0) = (m.sums.len(), m.lb.len());
            let (mut alo, mut ahi) = (f64::MAX, f64::MIN);
            let (lx, base) = (&tab.lxw[hn], qi * so.nl);
            for l in ud.lstart[d] as usize..ud.lstart[d + 1] as usize {
                // only lines that carry an end piece of use
                if so.off[base + l] == so.off[base + l + 1] { continue; }
                let a = dot(ud.lp[l], nn);
                alo = alo.min(a);
                ahi = ahi.max(a);
                m.lb.push(dot(lx[l], nn) / nn2);
                m.ll.push(l as u32);
                m.sums.extend(tmp.iter().map(|v| a + v));
            }
            let ns = m.sums.len() - s0;
            m.sums.resize((s0 + ns + W - 1) / W * W, 1e300);
            for a in 0..3 { m.n[a].push(nv[a]); }
            // a hair wider than the 1e-5 of the test, which stays the judge
            m.lo.push(alo + tlo - 1.0001e-5);
            m.hi.push(ahi + thi + 1.0001e-5);
            m.pr.push(Pair { m: scale(mv(r, cross(wd, nn)), 1.0 / nn2), rex: srex[qi] - 2e-6, s0: s0 as u32, ns: ns as u32, r0: ra as u32, k: (rb - ra) as u32, l0: l0 as u32, hn: hn as u8, qi: qi as u8 });
        }
    }
    let pad = (m.pr.len() + W - 1) / W * W;
    for a in 0..3 { m.n[a].resize(pad, 0.0); }
    // padding is never in range
    m.lo.resize(pad, 1e300);
    m.hi.resize(pad, -1e300);
    if ST {
        st[MEMOS] += 1;
        st[NEAR] += pts.len() as u64;
        st[PAIRS] += m.pr.len() as u64;
        st[SUMS] += m.pr.iter().map(|p| p.ns as u64).sum::<u64>();
        st[NS_DIR] += (t1.unwrap() - t0.unwrap()).as_nanos() as u64;
        st[NS_MEMO] += t1.unwrap().elapsed().as_nanos() as u64;
    }
}

/// One node against a memo: the candidates (row, end piece), unsorted. `o` is the node's point
/// of the seed axis.
#[cfg_attr(feature = "prof", inline(never))]
fn node<const ST: bool>(m: &Memo, fl: &Flat, ok: &[SeedOk], o: V3, maxrad: f64, inside: (f64, f64), hb: &mut Vec<f64>, ix: &mut Vec<u32>, out: &mut Vec<(u32, u32)>, st: &mut [u64; NST]) {
    let t0 = ST.then(Instant::now);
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
    let n0 = out.len();
    let (mut cmps, mut matches, mut kept) = (0u64, 0u64, 0u64);
    for &pi in &ix[..nin] {
        let (p, h) = (&m.pr[pi as usize], hb[pi as usize]);
        let s = &m.sums[p.s0 as usize..(p.s0 as usize + p.ns as usize + W - 1) / W * W];
        if ST { cmps += p.ns as u64; }
        for (ci, ch) in s.chunks_exact(W).enumerate() {
            let mut any = false;
            for i in 0..W { any |= (ch[i] - h).abs() < 1e-5; }
            if !any { continue; }
            for i in 0..W {
                if !((ch[i] - h).abs() < 1e-5) { continue; }
                // row k of the class and line l of the direction are coplanar with the seed axis
                let (l, k) = ((ci * W + i) / p.k as usize, (ci * W + i) % p.k as usize);
                let row = p.r0 as usize + k;
                // the centre they meet at, within the limits `entry` will apply (looser here)
                let sc = m.lb[p.l0 as usize + l] - (dot(o, p.m) - (fl.t[0][row] * p.m[0] + fl.t[1][row] * p.m[1] + fl.t[2][row] * p.m[2]));
                if ST { matches += 1; }
                if sc.abs() < p.rex || sc.abs() < 5e-7 || sc.abs() > maxrad + 1e-6 || (sc > inside.0 + 1e-6 && sc < inside.1 - 1e-6) { continue; }
                if ST { kept += 1; }
                // A filter on (pair, row, line, centre) that needs nothing but those belongs
                // here: every candidate of the scan passes this point once per (row, line).
                let (so, li) = (&ok[p.hn as usize], fl.rid[row]);
                let b = p.qi as usize * so.nl + m.ll[p.l0 as usize + l] as usize;
                for &e in &so.ent[so.off[b] as usize..so.off[b + 1] as usize] { out.push((li, e)); }
            }
        }
    }
    if ST {
        st[NODES] += 1;
        st[VISITS] += m.pr.len() as u64;
        st[INRANGE] += nin as u64;
        st[CMPS] += cmps;
        st[MATCHES] += matches;
        st[KEPT] += kept;
        st[CANDS] += (out.len() - n0) as u64;
        st[NS_NODE] += t0.unwrap().elapsed().as_nanos() as u64;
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
        if e.stat { build::<true>(&mut m, tab, fl, pt, u, &ctx.scos, &ctx.srex, &e.ok, &e.sabs, &mut e.pts, &mut e.tmp, &mut e.st); }
        else { build::<false>(&mut m, tab, fl, pt, u, &ctx.scos, &ctx.srex, &e.ok, &e.sabs, &mut e.pts, &mut e.tmp, &mut e.st); }
    } else if e.check {
        assert!(dist(u, m.u) < 1e-6, "scan engine: a memo node is shared by chain nodes with different rotations");
    }
    out.clear();
    if e.stat { node::<true>(&m, fl, &e.ok, o, ctx.maxrad, ctx.inside, &mut e.hb, &mut e.ix, out, &mut e.st); }
    else { node::<false>(&m, fl, &e.ok, o, ctx.maxrad, ctx.inside, &mut e.hb, &mut e.ix, out, &mut e.st); }
    let ts = e.stat.then(Instant::now);
    out.sort_unstable();
    if let Some(t) = ts { e.st[NS_SORT] += t.elapsed().as_nanos() as u64; }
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
