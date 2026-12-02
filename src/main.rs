mod canon;
mod centre;
mod combine;
mod decorate;
mod geom;
mod pin;
mod scan;
mod simd;
mod solids;
mod validate;
use geom::*;
use solids::Solid;
use std::collections::HashSet;
use std::io::Write;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::Mutex;

static G_TESTS: AtomicU64 = AtomicU64::new(0);
static G_HITS: AtomicU64 = AtomicU64::new(0);
static G_QUICK: AtomicU64 = AtomicU64::new(0);
static G_VAL_NS: AtomicU64 = AtomicU64::new(0);
/// with WATCH: time in `scan`, and in the exact tests on what the scans found (`join_apply`,
/// `replay`; this includes `validate`)
static G_SCAN_NS: AtomicU64 = AtomicU64::new(0);
static G_APPLY_NS: AtomicU64 = AtomicU64::new(0);
const RNAMES: [&str; 12] = ["overlap-centre", "overlap-chain", "overlap-sphere", "overlap", "contact", "q-prescreen", "q-proxy", "nonmanifold", "pinch", "disconnected", "genus0", "other"];
static G_R: [AtomicU64; 12] = [const { AtomicU64::new(0) }; 12];
static G_RNS: [AtomicU64; 12] = [const { AtomicU64::new(0) }; 12];
static G_DONE: AtomicU64 = AtomicU64::new(0);
/// SAMPLE_L1=K,R in the environment: from the seed, follow only the first links whose position
/// in the link list is R modulo K. A benchmark aid: a heavy seed cut to a share of its tree, the
/// same share whatever the build. K = 1 follows them all.
static G_SAMPLE: [AtomicUsize; 2] = [AtomicUsize::new(1), AtomicUsize::new(0)];

static LOG: Mutex<Option<std::fs::File>> = Mutex::new(None);
/// Progress line to stderr and, once the output directory is open, to OUT/run.log.
fn say(msg: String) {
    eprintln!("{}", msg);
    if let Some(f) = LOG.lock().unwrap().as_mut() { let _ = writeln!(f, "{}", msg); }
}

const FLIP: M3 = [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];

struct AxEntry { solid: usize, face: usize, k: usize, order: usize, xp: Xf, p: V3, w: V3, bq: [usize; 3], nbq: usize }
#[derive(Clone)]
struct Link { solid: usize, g: usize, k: usize, h: usize, hn: usize, xp: Xf, exit: Xf, through: bool }

/// `axw[n]` holds the axis directions of `ax[n]` as padded structure-of-arrays for the vector dot product.
/// Distinct axis directions of `ax[n]` (padded structure-of-arrays) and, per direction, the entries that have it.
#[derive(Default)]
/// Within a direction the entries are sorted by axis line: `lstart[d]..lstart[d+1]` are the lines of
/// direction d, line i has a point `lp[i]` and the entries `lent[i]..lent[i+1]` of `ent`. `qm` is
/// each entry's usable axis orders as a bitmask, `ge3` whether its first one is 3 or more.
struct UDirs { w: [Vec<f64>; 3], n: usize, ent: Vec<u32>, lstart: Vec<u32>, lp: Vec<V3>, lent: Vec<u32>, qm: Vec<u8>, ge3: Vec<bool>, solid: Vec<u32> }
/// Links of one list that share an exit rotation (and exit polygon): the seed axis direction in
/// their exit frames is the same, so one scan of the direction table serves all of them.
struct RotClass { r: M3, hn: usize, links: Vec<u32>, t: Vec<V3> }

/// `pqk[i]` goes with `pq[i]`: a top-order axis of the generated group nearest the first generator's
/// axis, in the frame (e2, e3, u) of the two generator axes, and how many such axes ring it.
/// Every direction an end-piece axis can have in the frame of the node the last link leaves from
/// (rotation class x axis direction), with opposite and repeated directions merged. `mem` lists
/// the (class, direction) pairs behind each one.
#[derive(Default)]
struct Points { w: [Vec<f64>; 3], n: usize, start: Vec<u32>, mem: Vec<(u32, u32)>, grid: Option<Grid> }
/// The directions of a large `Points` table are stored cell by cell of a cube-map grid: cell i
/// holds points `start[i]..start[i+1]`, all within chord `DIL[lvl] / 4096` of its centre `c`.
/// `p` is a compact single-precision copy of the directions, read cell by cell: blocks of
/// `simd::W` directions, each block its x, y and z columns (`scan::blocks`).
/// The cells are listed block by block of 4 x 4 grid cells (`cube_cell`): block b is cells
/// `cb[b]..cb[b + 1]`, for a pass that looks at blocks first (scan.rs).
struct Grid { c: [Vec<f64>; 3], n: usize, start: Vec<u32>, lvl: usize, p: Vec<[[f32; simd::W]; 3]>, cb: Vec<u32> }
/// How far, in angle bins, the allowed bins are widened for a grid; one bitmap per entry.
const DIL: [usize; 7] = [16, 32, 64, 128, 256, 512, 1024];

/// The cell of direction x in a cube-map grid of n x n cells per face. The number is a block
/// of 4 x 4 cells times 16 plus the place in the block, so that sorting by it keeps the cells of
/// a block together.
fn cube_cell(x: V3, n: usize) -> usize {
    let a = [x[0].abs(), x[1].abs(), x[2].abs()];
    let m = if a[0] >= a[1] && a[0] >= a[2] { 0 } else if a[1] >= a[2] { 1 } else { 2 };
    let f = 2 * m + (x[m] < 0.0) as usize;
    let q = |v: f64| (((v / a[m] + 1.0) * 0.5 * n as f64) as usize).min(n - 1);
    let (q1, q2, nb) = (q(x[(m + 1) % 3]), q(x[(m + 2) % 3]), (n + 3) / 4);
    ((f * nb + q1 / 4) * nb + q2 / 4) * 16 + q1 % 4 * 4 + q2 % 4
}

/// Compound links for the suffix join, one level per number j >= 1 of through links. Row i of
/// `rows[n]` is j + 1 numbers: a link X of `links[n]` that is not a through link, then T1..Tj,
/// each an index into `thru` of the polygon the link before it leaves through. `rc[n]` and
/// `pt[n]` are for these rows what `Tables::rc` and `Tables::pt` are for single links, built on
/// the composite exit transforms X.exit * T1.exit * .. * Tj.exit, with the row number where a
/// single-link class has a link number. So one join answers "X, then j through links, then an
/// end piece" for every X at once.
/// `fl[n]` is the flat copy the scan engine reads (empty with --old-scan).
struct Compound { rows: Vec<Vec<u32>>, rc: Vec<Vec<RotClass>>, pt: Vec<Points>, fl: Vec<scan::Flat> }
impl Compound {
    /// bytes the level's tables hold
    fn bytes(&self) -> usize {
        let rows: usize = self.rows.iter().map(|v| v.capacity() * 4).sum();
        let rc: usize = self.rc.iter().flatten().map(|c| 128 + c.links.capacity() * 4 + c.t.capacity() * 24).sum();
        let pt: usize = self.pt.iter().map(|p| p.w.iter().map(|v| v.capacity() * 8).sum::<usize>() + p.start.capacity() * 4 + p.mem.capacity() * 8
            + p.grid.as_ref().map_or(0, |g| g.c.iter().map(|v| v.capacity() * 8).sum::<usize>() + (g.start.capacity() + g.cb.capacity()) * 4 + g.p.capacity() * 12 * simd::W)).sum();
        rows + rc + pt + self.fl.iter().map(|f| f.bytes()).sum::<usize>()
    }
}
/// Bytes charged against --table-mem while `points` builds one table, per merged direction and
/// per (class, direction) pair: the table itself (40 and 8) plus what the build holds at its
/// worst moment (the key map while it grows, the sort buffers).
const PT_DIR: usize = 164;
const PT_PAIR: usize = 32;
/// Most compound levels ever built, plus one (`visit` keeps a cursor per level in a fixed array).
const MAXLV: usize = 16;

/// The compound rows behind an n-gon one through link longer than `prev` (rows of `j` numbers;
/// for j = 1 the non-through links of `list` themselves), and their rotation classes, keyed as
/// for single links. Returns the bytes they hold. None once those bytes, plus what the direction
/// pairs of the classes will cost in `points`, pass `lim`.
fn compound(list: &[Link], thru: &[Vec<Link>], ud: &[UDirs], prev: &[u32], j: usize, lim: usize) -> Option<(Vec<u32>, Vec<RotClass>, usize)> {
    // composite exit transform and exit polygon of a row
    let walk = |row: &[u32]| -> (Xf, usize) {
        let l = &list[row[0] as usize];
        let (mut x, mut hn) = (l.exit, l.hn);
        for &t in &row[1..] { let l = &thru[hn][t as usize]; x = x.mul(&l.exit); hn = l.hn; }
        (x, hn)
    };
    let nrows: usize = prev.chunks_exact(j).map(|row| thru[walk(row).1].len()).sum();
    // per row: its numbers, and a row number and a translation in its class (vectors that grow by doubling)
    let rowb = 4 * (j + 1) + 2 * (4 + 24);
    if nrows > u32::MAX as usize || nrows.saturating_mul(rowb) > lim { return None; }
    let mut rows: Vec<u32> = Vec::with_capacity(nrows * (j + 1));
    let mut keys: std::collections::HashMap<[i64; 10], usize> = Default::default();
    let mut out: Vec<RotClass> = Vec::new();
    let (mut held, mut pairs) = (nrows * rowb, 0usize);
    for row in prev.chunks_exact(j) {
        let (x0, h0) = walk(row);
        for (ti, t) in thru[h0].iter().enumerate() {
            let i = rows.len() / (j + 1);
            rows.extend_from_slice(row);
            rows.push(ti as u32);
            let x = x0.mul(&t.exit);
            let mut k = [t.hn as i64; 10];
            for a in 0..3 { for b in 0..3 { k[a * 3 + b] = (x.r[a][b] * 1e8).round() as i64; } }
            let c = *keys.entry(k).or_insert_with(|| { out.push(RotClass { r: x.r, hn: t.hn, links: Vec::new(), t: Vec::new() }); out.len() - 1 });
            if out[c].links.is_empty() { held += 400; pairs += ud[t.hn].n; }
            out[c].links.push(i as u32);
            out[c].t.push(x.t);
        }
        if held.saturating_add(pairs.saturating_mul(PT_PAIR)) > lim { return None; }
    }
    Some((rows, out, held))
}

struct Tables { pt: [Vec<Points>; 2], pqk: Vec<(V3, usize)>, ud: Vec<UDirs>, rc: [Vec<Vec<RotClass>>; 2], axw: Vec<[Vec<f64>; 3]>, sc: [(f64, f64); 6], ax: Vec<Vec<AxEntry>>, links: Vec<Vec<Link>>, thru: Vec<Vec<Link>>, cosset: Vec<f64>, pq: Vec<(usize, usize, f64, Vec<(usize, usize)>)>, cosbin: Vec<bool>,
    /// `at[j - 1]`: the compound tables with j through links; `atlog`: what was built, for the log;
    /// `thix[n][i]`: where `thru[n][i]` sits in `links[n]`
    at: Vec<Compound>, atlog: Vec<String>, thix: Vec<Vec<u32>>,
    /// for the scan engine: `fl[1][n]` the flat copy of `rc[1][n]` and `pt[1][n]` (`fl[0]` stays
    /// empty: the through-only tables are never scanned by it); `lxw[n][l]` = lp x w of line l of `ud[n]`
    fl: [Vec<scan::Flat>; 2], lxw: Vec<Vec<V3>> }

/// `atlev`: how many levels of compound tables the job can use; `atmem`: the bytes they may take.
/// `eng`: also build what the scan engine reads.
fn build_tables(lib: &[Solid], active: &[bool], linkok: &[bool], struts: bool, atlev: usize, atmem: usize, eng: bool) -> Tables {
    let mut ax: Vec<Vec<AxEntry>> = (0..11).map(|_| Vec::new()).collect();
    let mut links: Vec<Vec<Link>> = (0..11).map(|_| Vec::new()).collect();
    for (si, s) in lib.iter().enumerate() {
        if !active[si] { continue; }
        for &(g, k) in &s.flags {
            let n = s.faces[g].len();
            let fi = s.frames[g][k].inv();
            let xp = Xf { r: mmul(&FLIP, &fi.r), t: mv(&FLIP, fi.t) };
            for &(u, order) in &s.axes {
                // orders usable for B's rotation: the divisors >= 3, else the 2-fold
                let mut bq = [2usize; 3];
                let mut nbq = 0;
                for d in divisors(order) { if d >= 3 { bq[nbq] = d; nbq += 1; } }
                if nbq == 0 { nbq = 1; }
                ax[n].push(AxEntry { solid: si, face: g, k, order, xp, p: xp.t, w: mv(&xp.r, u), bq, nbq });
            }
            for h in 0..s.faces.len() {
                if h == g || !linkok[si] { continue; }
                let through = dot(s.fnorm[h], s.fnorm[g]) < -1.0 + 1e-9;
                // strut mode: the free ("through") links are only base to base through a prism or
                // antiprism over this polygon; every other link counts against --any
                let through = if struts { through && s.faces[h].len() == n && s.v.len() == 2 * n } else { through };
                links[n].push(Link { solid: si, g, k, h, hn: s.faces[h].len(), xp, exit: xp.mul(&s.frames[h][0]), through });
            }
        }
    }
    // allowed |cos| between distinct axes of the polyhedral groups
    let phi = (1.0 + 5f64.sqrt()) / 2.0;
    let o0 = [0.0; 3];
    let gi = closure(&[Xf::about(o0, unit([0.0, 1.0, phi]), 0.4 * std::f64::consts::PI), Xf::about(o0, unit([1.0, 1.0, 1.0]), 2.0 * std::f64::consts::PI / 3.0)], 60).unwrap();
    let go = closure(&[Xf::about(o0, [0.0, 0.0, 1.0], 0.5 * std::f64::consts::PI), Xf::about(o0, [1.0, 0.0, 0.0], 0.5 * std::f64::consts::PI)], 24).unwrap();
    assert_eq!(gi.len(), 60);
    assert_eq!(go.len(), 24);
    let mut cosset: Vec<f64> = Vec::new();
    let mut pq: Vec<(usize, usize, f64, Vec<(usize, usize)>)> = Vec::new();
    for g in [&gi, &go] {
        let rs: Vec<M3> = g.iter().map(|x| x.r).collect();
        let axs = group_axes(&rs);
        for i in 0..axs.len() { for j in 0..axs.len() { for sg in [1.0, -1.0] {
            if i == j { continue; }
            let aj = scale(axs[j].0, sg);
            let c = dot(axs[i].0, aj);
            if !cosset.iter().any(|x| (x - c.abs()).abs() < 1e-9) { cosset.push(c.abs()); }
            if pq.iter().any(|x| x.0 == axs[i].1 && x.1 == axs[j].1 && (x.2 - c).abs() < 1e-9) { continue; }
            // signed cos fixes the pair of generators up to a rotation, so the recipe transfers
            let o0 = [0.0; 3];
            let tau = 2.0 * std::f64::consts::PI;
            if let Some(rec) = closure_recipe(&[Xf::about(o0, axs[i].0, tau / axs[i].1 as f64), Xf::about(o0, aj, tau / axs[j].1 as f64)], 60) {
                pq.push((axs[i].1, axs[j].1, c, rec));
            }
        } } }
    }
    let mut cosbin = vec![false; 4098];
    for c in &cosset { let b = (c * 4096.0) as usize; for k in b.saturating_sub(1)..=(b + 1).min(4097) { cosbin[k] = true; } }
    let thru: Vec<Vec<Link>> = links.iter().map(|v| v.iter().filter(|l| l.through).cloned().collect()).collect();
    let axw: Vec<[Vec<f64>; 3]> = ax.iter().map(|v| {
        let m = (v.len() + simd::W - 1) / simd::W * simd::W;
        let col = |i: usize| -> Vec<f64> { (0..m).map(|k| if k < v.len() { v[k].w[i] } else { 0.0 }).collect() };
        [col(0), col(1), col(2)]
    }).collect();
    let mut sc = [(0.0, 1.0); 6];
    for k in 2..6 { sc[k] = (2.0 * std::f64::consts::PI / k as f64).sin_cos(); }
    let ud: Vec<UDirs> = ax.iter().map(|v| {
        let mut keys: std::collections::HashMap<[i64; 3], usize> = Default::default();
        let mut dirs: Vec<V3> = Vec::new();
        let mut mem: Vec<Vec<u32>> = Vec::new();
        for (i, e) in v.iter().enumerate() {
            let k = [(e.w[0] * 1e8).round() as i64, (e.w[1] * 1e8).round() as i64, (e.w[2] * 1e8).round() as i64];
            let d = *keys.entry(k).or_insert_with(|| { dirs.push(e.w); mem.push(Vec::new()); dirs.len() - 1 });
            mem[d].push(i as u32);
        }
        let m = (dirs.len() + simd::W - 1) / simd::W * simd::W;
        let col = |i: usize| -> Vec<f64> { (0..m).map(|k| if k < dirs.len() { dirs[k][i] } else { 0.0 }).collect() };
        let (mut ent, mut lstart, mut lp, mut lent) = (Vec::new(), vec![0u32], Vec::new(), Vec::new());
        for (d, g) in mem.iter().enumerate() {
            // entries whose axes are the same line (same point up to a shift along the direction)
            let wd = dirs[d];
            let lkey = |i: u32| -> [i64; 3] { let p = v[i as usize].p; let q = sub(p, scale(wd, dot(p, wd))); [(q[0] * 1e7).round() as i64, (q[1] * 1e7).round() as i64, (q[2] * 1e7).round() as i64] };
            let mut g: Vec<u32> = g.clone();
            g.sort_by_key(|&i| (lkey(i), i));
            for (k, &i) in g.iter().enumerate() {
                if k == 0 || lkey(g[k - 1]) != lkey(i) { lp.push(v[i as usize].p); lent.push(ent.len() as u32); }
                ent.push(i);
            }
            lstart.push(lp.len() as u32);
        }
        lent.push(ent.len() as u32);
        let qm = ent.iter().map(|&i| { let e = &v[i as usize]; e.bq[..e.nbq].iter().fold(0u8, |a, q| a | 1 << q) }).collect();
        let ge3 = ent.iter().map(|&i| v[i as usize].bq[0] >= 3).collect();
        let solid = ent.iter().map(|&i| v[i as usize].solid as u32).collect();
        UDirs { w: [col(0), col(1), col(2)], n: dirs.len(), ent, lstart, lp, lent, qm, ge3, solid }
    }).collect();
    let classes = |lists: &Vec<Vec<Link>>| -> Vec<Vec<RotClass>> { lists.iter().map(|v| {
        let mut keys: std::collections::HashMap<[i64; 10], usize> = Default::default();
        let mut out: Vec<RotClass> = Vec::new();
        for (i, l) in v.iter().enumerate() {
            let mut k = [l.hn as i64; 10];
            for a in 0..3 { for b in 0..3 { k[a * 3 + b] = (l.exit.r[a][b] * 1e8).round() as i64; } }
            let c = *keys.entry(k).or_insert_with(|| { out.push(RotClass { r: l.exit.r, hn: l.hn, links: Vec::new(), t: Vec::new() }); out.len() - 1 });
            out[c].links.push(i as u32);
            out[c].t.push(l.exit.t);
        }
        out
    }).collect() };
    let rc = [classes(&thru), classes(&links)];
    // the compound tables are built under a budget: `points` stops, and says so in `ptover`, once
    // the table it is working on would take more than `ptlim` bytes
    let (ptlim, ptover) = (std::cell::Cell::new(usize::MAX), std::cell::Cell::new(false));
    let points = |cls: &Vec<Vec<RotClass>>| -> Vec<Points> { cls.iter().map(|v| {
        let mut keys: std::collections::HashMap<[i64; 3], u32> = Default::default();
        let mut dirs: Vec<V3> = Vec::new();
        let mut pairs: Vec<(u32, u32, u32)> = Vec::new();
        for (ci, c) in v.iter().enumerate() {
            if dirs.len().saturating_mul(PT_DIR).saturating_add(pairs.len().saturating_mul(PT_PAIR)) > ptlim.get() { ptover.set(true); return Points::default(); }
            let u = &ud[c.hn];
            for d in 0..u.n {
                let x = mv(&c.r, [u.w[0][d], u.w[1][d], u.w[2][d]]);
                let mut k = [(x[0] * 1e7).round() as i64, (x[1] * 1e7).round() as i64, (x[2] * 1e7).round() as i64];
                let neg = [-k[0], -k[1], -k[2]];
                if neg > k { k = neg; }
                let pi = *keys.entry(k).or_insert_with(|| { dirs.push(x); dirs.len() as u32 - 1 });
                pairs.push((pi, ci as u32, d as u32));
            }
        }
        // large tables: order the directions by grid cell
        let mut grid = None;
        if dirs.len() >= 8192 && std::env::var("NO_GRID").is_err() {
            // about 32 directions per cell measured best (16 to 64 is flat; finer grids lose to the pass over the cells)
            let n = ((dirs.len() as f64 / 6.0 / 32.0).sqrt() as usize).clamp(8, 1024);
            let cell: Vec<usize> = dirs.iter().map(|x| cube_cell(*x, n)).collect();
            let mut order: Vec<u32> = (0..dirs.len() as u32).collect();
            order.sort_by_key(|&i| cell[i as usize]);
            let mut newidx = vec![0u32; dirs.len()];
            for (k, &o) in order.iter().enumerate() { newidx[o as usize] = k as u32; }
            for p in pairs.iter_mut() { p.0 = newidx[p.0 as usize]; }
            let sorted: Vec<V3> = order.iter().map(|&o| dirs[o as usize]).collect();
            let (mut cs, mut st): (Vec<V3>, Vec<u32>) = (Vec::new(), vec![0]);
            let mut cb: Vec<u32> = Vec::new();
            let mut chord: f64 = 0.0;
            let mut a = 0;
            while a < sorted.len() {
                let id = cell[order[a] as usize];
                if a == 0 || id / 16 != cell[order[a - 1] as usize] / 16 { cb.push(cs.len() as u32); }
                let mut b = a;
                let mut sum = [0.0; 3];
                while b < sorted.len() && cell[order[b] as usize] == id { sum = add(sum, sorted[b]); b += 1; }
                let c = unit(sum);
                for x in &sorted[a..b] { chord = chord.max(dist(*x, c)); }
                cs.push(c);
                st.push(b as u32);
                a = b;
            }
            cb.push(cs.len() as u32);
            dirs = sorted;
            // |u.x - u.c| <= |x - c| for a unit u; two bins of slack for rounding
            let need = (chord * 4096.0).ceil() as usize + 2;
            if let Some(lvl) = DIL.iter().position(|d| *d >= need) {
                let m = (cs.len() + simd::W - 1) / simd::W * simd::W;
                let col = |i: usize| -> Vec<f64> { (0..m).map(|k| if k < cs.len() { cs[k][i] } else { 0.0 }).collect() };
                grid = Some(Grid { c: [col(0), col(1), col(2)], n: cs.len(), start: st, lvl, p: scan::blocks(dirs.len(), |k| dirs[k]), cb });
            }
        }
        pairs.sort_unstable();
        let mut start = vec![0u32; dirs.len() + 1];
        for p in &pairs { start[p.0 as usize + 1] += 1; }
        for i in 0..dirs.len() { start[i + 1] += start[i]; }
        let m = (dirs.len() + simd::W - 1) / simd::W * simd::W;
        let col = |i: usize| -> Vec<f64> { (0..m).map(|k| if k < dirs.len() { dirs[k][i] } else { 0.0 }).collect() };
        Points { w: [col(0), col(1), col(2)], n: dirs.len(), start, mem: pairs.iter().map(|p| (p.1, p.2)).collect(), grid }
    }).collect() };
    let pt = [points(&rc[0]), points(&rc[1])];
    // Compound tables for the suffix join, level by level for as long as they fit the budget. A
    // level is kept only if all of it fits; the search falls back to the link loop where a node
    // would need a level that is missing.
    let mut at: Vec<Compound> = Vec::new();
    let mut atlog: Vec<String> = Vec::new();
    let mut used = 0usize;
    for j in 1..=atlev.min(MAXLV - 1) {
        let t0 = std::time::Instant::now();
        let mut lvl = Compound { rows: Vec::new(), rc: Vec::new(), pt: Vec::new(), fl: Vec::new() };
        for n in 0..links.len() {
            let first: Vec<u32>;
            let prev: &[u32] = if j == 1 { first = (0..links[n].len() as u32).filter(|&i| !links[n][i as usize].through).collect(); &first } else { &at[j - 2].rows[n] };
            let (rows, cls, held) = match compound(&links[n], &thru, &ud, prev, j, atmem.saturating_sub(used)) { Some(x) => x, None => break };
            used += held;
            lvl.rows.push(rows);
            lvl.rc.push(cls);
        }
        if lvl.rc.len() == links.len() {
            for n in 0..links.len() {
                // one polygon at a time, so the limit can follow what is already built
                ptlim.set(atmem.saturating_sub(used));
                let one = vec![std::mem::take(&mut lvl.rc[n])];
                let p = points(&one).pop().unwrap();
                lvl.rc[n] = one.into_iter().next().unwrap();
                if ptover.get() { break; }
                used += p.n * 40 + p.mem.len() * 8;
                lvl.pt.push(p);
            }
            ptlim.set(usize::MAX);
        }
        if lvl.pt.len() < links.len() {
            atlog.push(format!("join: suffix level {} and up not built: over --table-mem {:.2} GB ({:.2} GB in use by lower levels); nodes that need them loop over the links instead", j, atmem as f64 / 1e9, at.iter().map(|c| c.bytes()).sum::<usize>() as f64 / 1e9));
            break;
        }
        if eng { lvl.fl = lvl.rc.iter().zip(&lvl.pt).map(|(c, p)| scan::Flat::new(c, p)).collect(); }
        atlog.push(format!("join: suffix level {} rows {:?} rotation classes {:?} merged directions {:?} {:.2} GB built in {:.1}s", j, lvl.rows.iter().map(|v| v.len() / (j + 1)).collect::<Vec<_>>(),
            lvl.rc.iter().map(|v| v.len()).collect::<Vec<_>>(), lvl.pt.iter().map(|v| v.n).collect::<Vec<_>>(), lvl.bytes() as f64 / 1e9, t0.elapsed().as_secs_f64()));
        at.push(lvl);
    }
    let tau = 2.0 * std::f64::consts::PI;
    let pqk: Vec<(V3, usize)> = pq.iter().map(|(p, q, c, rec)| {
        let gens = [Xf::about(o0, [0.0, 0.0, 1.0], tau / *p as f64), Xf::about(o0, [(1.0 - c * c).sqrt(), 0.0, *c], tau / *q as f64)];
        let mut el = Vec::new();
        from_recipe(&gens, rec, &mut el);
        let rs: Vec<M3> = el.iter().map(|x| x.r).collect();
        let mut dirs: Vec<(V3, usize)> = Vec::new();
        for (d, o) in group_axes(&rs) { if d[2].abs() < 1.0 - 1e-6 { dirs.push((d, o)); dirs.push((scale(d, -1.0), o)); } }
        let top = dirs.iter().map(|x| x.1).max().unwrap_or(0);
        let cmax = dirs.iter().filter(|x| x.1 == top).map(|x| x.0[2]).fold(-2.0, f64::max);
        let sel: Vec<V3> = dirs.iter().filter(|x| x.1 == top && x.0[2] > cmax - 1e-6).map(|x| x.0).collect();
        let m = sel.len();
        if m == 0 { return ([0.0; 3], 0); }
        // they must be evenly spaced about the first axis, or the key below is not canonical
        let mut az: Vec<f64> = sel.iter().map(|d| d[1].atan2(d[0]).rem_euclid(tau / m as f64)).collect();
        az.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let spread = az[m - 1] - az[0];
        if spread > 1e-6 && (tau / m as f64 - spread) > 1e-6 { return ([0.0; 3], 0); }
        (sel[0], m)
    }).collect();
    let thix: Vec<Vec<u32>> = links.iter().map(|v| (0..v.len() as u32).filter(|&i| v[i as usize].through).collect()).collect();
    let fl = [Vec::new(), if eng { rc[1].iter().zip(&pt[1]).map(|(c, p)| scan::Flat::new(c, p)).collect() } else { Vec::new() }];
    let lxw: Vec<Vec<V3>> = ud.iter().map(|u| (0..u.n).flat_map(|d| (u.lstart[d] as usize..u.lstart[d + 1] as usize).map(move |l| cross(u.lp[l], [u.w[0][d], u.w[1][d], u.w[2][d]]))).collect()).collect();
    Tables { pt, pqk, ud, rc, axw, sc, ax, links, thru, cosset, pq, cosbin, at, atlog, thix, fl, lxw }
}

struct Shared {
    seen: HashSet<String>,
    /// `--new-hulls`: the convex hulls already known (group, circumradius, inradius, hull face sizes,
    /// as results.tsv prints them); a toroid on one of them is counted but not recorded
    hulls: Option<HashSet<String>>,
    tsv: std::fs::File,
    jsonl: std::fs::File,
    ckpt: std::fs::File,
    /// `--partials`: every collision-free hit, for `--combine`
    part: Option<std::fs::File>,
    /// `--partial-keys`: only placements listed here are written (seed, axis, key), matched within one unit of rounding
    pkeys: Option<HashSet<[i64; 5]>>,
    n: usize,
    reasons: std::collections::HashMap<&'static str, u64>,
}

struct Ctx<'a> {
    lib: &'a [Solid],
    /// index of the seed axis in the seed solid's axis list
    ai: usize,
    /// run the (Q) screens before the collision test (off for --near and --partials)
    screen: bool,
    partials: bool,
    tab: &'a Tables,
    a: usize,
    u: V3,
    maxdepth: usize,
    ordered: bool,
    minorder: usize,
    near: usize,
    shared: &'a Mutex<Shared>,
    outdir: &'a str,
    tests: u64,
    hits: u64,
    desc: Vec<String>,
    reasons: std::collections::HashMap<&'static str, u64>,
    scratch: validate::Scratch,
    /// divisors >= 3 of the seed axis order
    pdiv: Vec<usize>,
    /// a centre s*u with s strictly inside this interval is strictly inside the seed piece
    inside: (f64, f64),
    st: Stats,
    /// rotations about the seed axis, one per usable order; known before the chain is built
    axrot: Vec<M3>,
    /// --max-radius: no piece centre may be further than this from the seed axis or the centre
    maxrad: f64,
    /// the centre filter (centre.rs): its tables, switches and counters
    cf: centre::State<'a>,
    pruned: u64,
    /// join the last chain level through the direction tables instead of scanning link by link
    join: bool,
    /// bitmap over the signed cos of the angle between the seed axis and an end axis: the values
    /// some group recipe accepts for this seed's axis orders, one bin of slack either side
    sbin: Box<[bool; 65536]>,
    /// `sbin` made symmetric under cos -> -cos, for directions stored up to sign
    ssym: Box<[bool; 65536]>,
    /// `ssym` widened by DIL[i] bins either way
    sdil: Vec<Box<[bool; 65536]>>,
    bins: Vec<i32>,
    /// the signed cos values behind `sbin`
    scos: Vec<f64>,
    /// for each of them, the second-axis orders some recipe accepts, as a bitmask
    sqm: Vec<u8>,
    /// per entry of `scos`: the smallest `seed_rex` among the recipes at that angle
    srex: Vec<f64>,
    seed_ov: u64,
    /// Per-node cache: group (as a set) -> what the chain so far, without link or end piece
    /// still to come, does under it. Cleared in `test`, which every node runs first.
    share: bool,
    check: bool,
    gc: std::collections::HashMap<[i64; 3], u32, std::hash::BuildHasherDefault<validate::Fx>>,
    gce: Vec<GEnt>,
    gcg: Vec<Xf>,
    gcent: Vec<validate::Ent>,
    gcstab: Vec<(u32, u32)>,
    gc_np: usize,
    ex: V3,
    ey: V3,
    pre_ov: u64,
    pre_q: u64,
    /// the last links of the chain while `join_apply` or `replay` is working on them, not yet in
    /// `desc`: (solid, face in, turn, face out)
    pend: Vec<(usize, usize, usize, usize)>,
    cand: Vec<(u32, u32)>,
    /// pinned search (--hull): the order of the group axis the seed sits on, the work counters
    /// (see PNAMES) and the links of the chain so far as (solid, face in, turn, face out)
    pp: usize,
    pn: [u64; 12],
    pstack: Vec<(usize, usize, usize, usize)>,
    /// pinned search, two arms: the closed arms of the pinned piece (see `Arm`), whether arms are being
    /// collected, the face of the pinned piece the current arm leaves through, and the --any budget
    arms: std::sync::Arc<Vec<Arm>>,
    newarms: Vec<Arm>,
    collect: bool,
    aface: usize,
    anytot: usize,
    pairs: u64,
    /// below a node with one arbitrary link left, join compound links instead of looping over that link
    suffix: bool,
    /// candidate buffers of `visit`, one set per nesting level, kept for reuse
    pool: Vec<Vec<Vec<(u32, u32)>>>,
    watch: bool,
    /// the scan engine's state for this seed (scan.rs)
    eng: scan::Eng,
    /// the list positions of the links `dfs_cls` is below, outermost first
    ord: Vec<u32>,
    /// with the scan engine on: the seed's results so far, each with `ord` when it came (`record`)
    held: Vec<(Vec<u32>, Held)>,
}

/// Per-thread counters, pushed to the shared atomics now and then so the hot path never
/// touches a cache line another thread writes.
#[derive(Default)]
struct Stats { calls: u64, tests: u64, hits: u64, quick: u64, quick_total: u64, val_ns: u64, r: [u64; 12], rns: [u64; 12], scan_ns: u64, apply_ns: u64 }
impl Stats {
    fn flush(&mut self) {
        G_TESTS.fetch_add(self.tests, Ordering::Relaxed);
        G_HITS.fetch_add(self.hits, Ordering::Relaxed);
        G_QUICK.fetch_add(self.quick, Ordering::Relaxed);
        G_VAL_NS.fetch_add(self.val_ns, Ordering::Relaxed);
        G_SCAN_NS.fetch_add(self.scan_ns, Ordering::Relaxed);
        G_APPLY_NS.fetch_add(self.apply_ns, Ordering::Relaxed);
        for k in 0..12 { if self.r[k] > 0 { G_R[k].fetch_add(self.r[k], Ordering::Relaxed); G_RNS[k].fetch_add(self.rns[k], Ordering::Relaxed); } }
        self.quick_total += self.quick;
        *self = Stats { calls: self.calls, quick_total: self.quick_total, ..Default::default() };
    }
}

/// verdict 1: the prefix orbit overlaps itself or is too big; 2: it fails the outermost-vertex
/// screen at `vs`; 0: neither.
struct GEnt { verdict: u8, vs: V3, far: f64, g0: usize, gl: usize, e0: usize, el: usize, s0: usize, sl: usize }

/// The seed sits on a p-fold axis of the group at distance |s| from the centre, so its nearest
/// copy sits on the neighbouring p-fold axis. Below this |s| their inscribed spheres overlap
/// (the same test and tolerance as `validate`), whatever the rest of the chain does.
fn seed_rex(inr: f64, p: usize, order: usize) -> f64 {
    let ang: f64 = match (order, p) {
        (24, 3) => (1.0f64 / 3.0).acos(),
        (24, 4) => std::f64::consts::FRAC_PI_2,
        (60, 3) => (5.0f64.sqrt() / 3.0).acos(),
        (60, 5) => 2.0f64.atan(),
        _ => return 0.0,
    };
    (inr - 5e-5) / (ang / 2.0).sin()
}

fn divisors(n: usize) -> Vec<usize> { [2usize, 3, 4, 5].iter().cloned().filter(|d| n % d == 0).collect() }

fn xf_json(x: &Xf) -> String {
    format!("[{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e}]",
        x.r[0][0], x.r[0][1], x.r[0][2], x.r[1][0], x.r[1][1], x.r[1][2], x.r[2][0], x.r[2][1], x.r[2][2], x.t[0], x.t[1], x.t[2])
}

pub fn write_off(path: &str, r: &validate::Res, lib: &[Solid]) {
    // companion file: the solid each boundary face belongs to
    let pcs: Vec<&str> = r.fsolid.iter().map(|s| lib[*s].name.as_str()).collect();
    std::fs::write(format!("{}.pieces", path), pcs.join("\n")).unwrap();
    let mut s = format!("OFF\n{} {} 0\n", r.pts.len(), r.faces.len());
    for p in &r.pts { s += &format!("{:.9} {:.9} {:.9}\n", p[0], p[1], p[2]); }
    for f in &r.faces {
        s += &format!("{}", f.len());
        for i in f { s += &format!(" {}", i); }
        s += "\n";
    }
    std::fs::write(path, s).unwrap();
}

#[cfg_attr(feature = "prof", inline(never))]
fn record(ctx: &mut Ctx, reps: &[(usize, Xf)], gens: &[Xf], centre: V3, res: Result<validate::Res, &'static str>) {
    let r = match res {
        Err(e) => { *ctx.reasons.entry(e).or_insert(0) += 1; return; }
        Ok(r) => r,
    };
    *ctx.reasons.entry("valid").or_insert(0) += 1;
    let good = r.a_viol == 0 && r.q_ok;
    if good { *ctx.reasons.entry("RAQT").or_insert(0) += 1; }
    if std::env::var("COUNT_UNIQUE").is_ok() {
        let (mut m1, mut m3) = (0.0, 0.0);
        for p in &r.pts { let d = dist(*p, centre); m1 += d; m3 += d * d * d; }
        let sig = format!("{} {} {} {} {} {} {} {:.4} {:.3} {:.2}", r.gorder, r.genus, r.nv, r.ne, r.nf, r.a_viol, r.q_missing, r.rcirc, m1, m3);
        if ctx.shared.lock().unwrap().seen.insert(sig) { *ctx.reasons.entry("valid-unique").or_insert(0) += 1; }
    }
    if !(good || (r.a_viol == 0 && !r.hull_faces.is_empty() && r.q_missing <= ctx.near)) { return; }
    let h = Held { r, good, reps: reps.to_vec(), gens: gens.to_vec(), centre, desc: ctx.desc.join(" > ") };
    // The scan engine takes the children of a node one rotation class at a time instead of in
    // list order. The first result to come wins a signature (which chain is written) and, under
    // --new-hulls, a hull (which toroid is written), so a seed's results are held back and
    // published at its end in the order `dfs` finds them.
    if ctx.eng.on { ctx.held.push((ctx.ord.clone(), h)); } else { publish(ctx, h); }
}

/// A result that passed `record`, for the output files.
struct Held { r: validate::Res, good: bool, reps: Vec<(usize, Xf)>, gens: Vec<Xf>, centre: V3, desc: String }

/// The seed's held results, in the order of `dfs`: by the list positions of the links `dfs_cls`
/// took on the way (a node's own results before its children's), then in the order they came,
/// which below the last `dfs_cls` is that of `dfs`.
fn publish_held(ctx: &mut Ctx) {
    let mut held = std::mem::take(&mut ctx.held);
    held.sort_by(|a, b| a.0.cmp(&b.0));
    for (_, h) in held { publish(ctx, h); }
}

/// Dedupe, the hull rule, then the output files.
fn publish(ctx: &mut Ctx, h: Held) {
    let Held { r, good, reps, gens, centre, desc } = h;
    let mut sh = ctx.shared.lock().unwrap();
    let names: Vec<String> = r.counts.iter().map(|(s, c)| format!("{}x{}", c, ctx.lib[*s].name)).collect();
    let (mut m1, mut m3) = (0.0, 0.0);
    for p in &r.pts { let d = dist(*p, centre); m1 += d; m3 += d * d * d; }
    let sig = format!("{} {} {} {} {} {} {} {:.4} {:.3} {:.2} {}", r.gorder, r.genus, r.nv, r.ne, r.nf, r.a_viol, r.q_missing, r.rcirc, m1, m3, names.join("+"));
    let sig = if std::env::var("WIDE_SIG").is_ok() { format!("{} q{} h{:?}", sig, r.q_edges, r.hull_faces) } else { sig };
    if !sh.seen.insert(sig.clone()) { return; }
    let hf: Vec<String> = r.hull_faces.iter().map(|n| n.to_string()).collect();
    if good {
        // one toroid per convex hull: the first, and none on a hull that is already known
        let hull = format!("{}\t{:.4}\t{:.4}\t{}", r.gorder, r.rcirc, r.rin, hf.join(","));
        if let Some(h) = sh.hulls.as_mut() { if !h.insert(hull) { *ctx.reasons.entry("known-hull").or_insert(0) += 1; return; } }
    }
    let id = sh.n;
    sh.n += 1;

    writeln!(sh.tsv, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}",
        id, if good { "RAQT" } else { "-" }, r.gorder, r.genus, r.npieces, r.a_viol, r.q_missing, r.q_edges,
        if r.hull_regular { "regular" } else { "irregular" }, r.rin, r.rcirc, if r.rin < 1e9 { r.rin / r.rcirc } else { 0.0 },
        hf.join(","), r.nv, r.ne, r.nf, names.join("+"), desc).unwrap();
    let rj: Vec<String> = reps.iter().map(|(s, x)| format!("{{\"solid\":\"{}\",\"xf\":{}}}", ctx.lib[*s].name, xf_json(x))).collect();
    let gj: Vec<String> = gens.iter().map(xf_json).collect();
    writeln!(sh.jsonl, "{{\"id\":{},\"good\":{},\"group\":{},\"genus\":{},\"centre\":[{:.15e},{:.15e},{:.15e}],\"reps\":[{}],\"gens\":[{}]}}",
        id, good, r.gorder, r.genus, centre[0], centre[1], centre[2], rj.join(","), gj.join(",")).unwrap();
    write_off(&format!("{}/off/{:06}.off", ctx.outdir, id), &r, ctx.lib);
    // last, so a result is only treated as known on resume once all its files exist
    writeln!(sh.ckpt, "sig {}\t{}", id, sig).unwrap();
}

#[cfg_attr(feature = "prof", inline(never))]
fn test(ctx: &mut Ctx, w: &Xf, n: usize, pieces: &mut Vec<(usize, Xf)>) {
    if !ctx.gce.is_empty() { ctx.gc.clear(); ctx.gce.clear(); ctx.gcg.clear(); ctx.gcent.clear(); ctx.gcstab.clear(); }
    ctx.gc_np = pieces.len();
    ctx.cf.node();
    let wi = w.inv();
    let o = wi.t;
    let u = mv(&wi.r, ctx.u);
    let tab = ctx.tab;
    let ents = &tab.ax[n];
    ctx.tests += ents.len() as u64;
    ctx.st.tests += ents.len() as u64;
    ctx.st.calls += 1;
    if ctx.st.calls & 0xfff == 0 { ctx.st.flush(); }
    // the angle between the seed axis and every candidate axis, binned in one vector pass; the
    // bitmap holds the angles some group recipe accepts for this seed
    let mut bins = std::mem::take(&mut ctx.bins);
    let [wx, wy, wz] = &tab.axw[n];
    bins.resize(wx.len(), 0);
    simd::bins(u, wx, wy, wz, &mut bins);
    for ci in 0..bins.len() / simd::W {
        if !bins[ci * simd::W..(ci + 1) * simd::W].iter().fold(false, |a, &b| a | ctx.sbin[b as usize & 0xffff]) { continue; }
        for i in ci * simd::W..((ci + 1) * simd::W).min(ents.len()) {
            if !ctx.sbin[bins[i] as usize & 0xffff] { continue; }
            entry(ctx, w, o, u, n, i, dot(u, ents[i].w), pieces);
        }
    }
    ctx.bins = bins;
}

/// Quick reject: inscribed spheres of chain pieces against their images under the generators.
/// Pairs among the first `clean` pieces are known not to overlap and are skipped.
#[cfg_attr(feature = "prof", inline(never))]
fn quick(lib: &[Solid], gens: &[Xf; 2], pieces: &[(usize, Xf)], clean: usize) -> bool {
    for g in gens {
        for (i1, &(s1, x1)) in pieces.iter().enumerate() {
            let c = g.ap(x1.t);
            for (i2, &(s2, x2)) in pieces.iter().enumerate() {
                if i1 < clean && i2 < clean { continue; }
                let r = lib[s1].inr + lib[s2].inr - 1e-4;
                let d = sub(c, x2.t);
                let d2 = dot(d, d);
                if d2 > 1e-10 && d2 < r * r { return true; }
            }
        }
    }
    false
}

/// The group cache key of a hit: the recipe (group order and p), where the centre is on the seed
/// axis and the roll of the group about that axis (`pqk`), the last two in units of 1e-6.
#[inline]
fn group_key(tab: &Tables, u: V3, ex: V3, ey: V3, ri: usize, s: f64, wb: V3, cs: f64) -> [i64; 3] {
    let (p, rec) = (tab.pq[ri].0, &tab.pq[ri].3);
    let (rv, m) = tab.pqk[ri];
    let e2 = unit(sub(wb, scale(u, cs)));
    let e3 = cross(u, e2);
    let r = add(add(scale(e2, rv[0]), scale(e3, rv[1])), scale(u, rv[2]));
    let per = 2.0 * std::f64::consts::PI / m as f64;
    let az = dot(r, ey).atan2(dot(r, ex)).rem_euclid(per);
    [(rec.len() * 8 + p) as i64, (s * 1e6).round() as i64, (az * 1e6).round() as i64]
}

use centre::{C_ELINK, C_END, C_LAST, C_PRE, C_PREFIX, C_SEED, C_SLAST, C_SPRE, C_XLAST, C_XPRE};

/// The tests of centre.rs on one (candidate, p, q) with the recipe `ri`. `pieces` is the seed and
/// the links, without the end piece (solid `sb`, at distance `db` from `centre` on the axis `wb`);
/// the first `npre` of them are the prefix the group cache judges. Returns the C_ bits: those of
/// the first test that fires or, with `all`, of every one, and then also where they fired. The
/// tests that need no frame go first, and of them the prefix: where a C_PREFIX test fires, the
/// cache entry of this group says prefix-overlap whichever hit fills it.
#[inline]
fn centre_tests(cf: &centre::Tabs, lib: &[Solid], pieces: &[(usize, Xf)], npre: usize, centre: V3, u: V3, wb: V3, s: f64, db: f64, sb: usize, ri: usize, p: usize, q: usize, exact: bool, all: bool, fired: &mut centre::Fired) -> u16 {
    let n = pieces.len();
    let mut why = 0;
    for i in 1..npre.min(n) {
        let k = cf.link(sub(pieces[i].1.t, centre), lib[pieces[i].0].inr, u, p, wb, q);
        if k != 0 { if !all { return C_PRE; } why |= C_PRE; fired.tab |= 1 << i; fired.forms |= k; }
    }
    let (ia, ib) = (lib[pieces[0].0].inr, lib[sb].inr);
    if cf.end_self(db, ib, q) { if !all { return C_END; } why |= C_END; }
    if cf.end_seed(s, db, ia, ib, p, q) { if !all { return C_SEED; } why |= C_SEED; }
    for i in npre.max(1)..n {
        let k = cf.link(sub(pieces[i].1.t, centre), lib[pieces[i].0].inr, u, p, wb, q);
        if k != 0 { if !all { return C_LAST; } why |= C_LAST; fired.tab |= 1 << i; fired.forms |= k; }
    }
    if !exact || n < 2 { return why; }
    // what is left meets the tests that know the roll of the group
    let f = centre::Frame::new(u, wb);
    for i in 1..n {
        let k = cf.link_exact(ri, &f, sub(pieces[i].1.t, centre), lib[pieces[i].0].inr, s, ia, db, ib);
        if k == 0 { continue; }
        let pre = i < npre;
        let bits = (if k & centre::X_OWN != 0 { if pre { C_XPRE } else { C_XLAST } } else { 0 }) | (if k & centre::X_SEED != 0 { if pre { C_SPRE } else { C_SLAST } } else { 0 }) | (if k & centre::X_END != 0 { C_ELINK } else { 0 });
        if !all { return bits; }
        why |= bits;
        fired.own |= ((k & centre::X_OWN != 0) as u32) << i;
        fired.seed |= ((k & centre::X_SEED != 0) as u32) << i;
        fired.end |= ((k & centre::X_END != 0) as u32) << i;
    }
    why
}

/// The centre filter on one (candidate, p, q) with the icosahedral recipe `ri`: the C_ bits that
/// condemn it, 0 if it stays. `cb` is the end piece's centre, `off` the distance between the two
/// axis lines (for the check only).
#[inline]
fn centre_filter(ctx: &mut Ctx, pieces: &[(usize, Xf)], centre: V3, wb: V3, cs: f64, s: f64, db: f64, cb: V3, sb: usize, ri: usize, off: f64) -> u16 {
    let tab = ctx.tab;
    let cf = ctx.cf.tabs.unwrap();
    let (p, q) = (tab.pq[ri].0, tab.pq[ri].1);
    let mut fired = centre::Fired::default();
    ctx.cf.stat[0] += 1;
    let mut why = centre_tests(cf, ctx.lib, pieces, ctx.gc_np, centre, ctx.u, wb, s, db, sb, ri, p, q, ctx.cf.exact, ctx.cf.check > 0, &mut fired);
    // CENTRE_TIME=K: the same call K times over, to weigh it
    for _ in 1..ctx.cf.time { why = std::hint::black_box(centre_tests(cf, ctx.lib, std::hint::black_box(pieces), ctx.gc_np, centre, ctx.u, wb, s, db, sb, ri, p, q, ctx.cf.exact, false, &mut fired)); }
    if ctx.cf.check > 0 {
        ctx.cf.chk.dev = [ctx.cf.chk.dev[0].max((tab.pq[ri].2 - cs).abs()), ctx.cf.chk.dev[1].max(off)];
        centre_check(ctx, pieces, centre, wb, cb, sb, ri, why, &fired);
    } else if why != 0 && why & C_PREFIX == 0 && ctx.cf.mode == 0 && ctx.cf.time == 0 && ctx.share && tab.pqk[ri].1 > 0 {
        // The prefix is not condemned, so the cache entry this candidate would have filled
        // without the filter may hold any verdict, and a candidate that is kept may come to use
        // that entry. Note what it takes to fill it the same way (see where `entry` fills the
        // cache). Where the prefix is condemned nothing is needed: the entry of this group says
        // prefix-overlap whichever candidate fills it (the margin of centre.rs covers the
        // resolution of the key). A node's list is bounded; a candidate that finds it full is
        // sent on to fill its entry now (C_FULL).
        if ctx.cf.log.len() >= ctx.cf.cap { why |= centre::C_FULL; } else {
            ctx.cf.stat[1] += 1;
            ctx.cf.log.push(centre::Dropped { s, wb, cs, ri: ri as u32, kaz: i64::MIN });
            ctx.cf.lkk.push((s * 1e6).round() as i64 * 8 + p as i64);
        }
    }
    why
}

/// The first candidate the centre filter dropped at this chain node whose group cache key is
/// `key` (its place in the node's list), if there is one. The compact keys (centre position and
/// p) are compared first; the roll is worked out only where they match, once.
fn dropped_first(ctx: &mut Ctx, key: [i64; 3]) -> Option<usize> {
    if key[0] >> 3 != 60 || ctx.cf.lkk.is_empty() { return None; }
    let kk = key[1] * 8 + (key[0] & 7);
    ctx.cf.stat[2] += 1;
    ctx.cf.stat[3] += ctx.cf.lkk.len() as u64;
    for i in 0..ctx.cf.lkk.len() {
        if ctx.cf.lkk[i] != kk { continue; }
        if ctx.cf.log[i].kaz == i64::MIN { let d = ctx.cf.log[i]; ctx.cf.log[i].kaz = group_key(ctx.tab, ctx.u, ctx.ex, ctx.ey, d.ri as usize, d.s, d.wb, d.cs)[2]; }
        if ctx.cf.log[i].kaz == key[2] { ctx.cf.stat[4] += 1; return Some(i); }
    }
    None
}

/// CENTRE_CHECK=N. Nothing is dropped; this counts what the filter would do, and for every N-th
/// condemned (candidate, p, q) builds the group as the reference does and applies the rule of
/// `validate::orbit` to all pairs of pieces directly: some pair must be rejected, and each test
/// that fired must be borne out by the very pair it names. Every N-th candidate the filter keeps
/// gets the same treatment, to show what is left for the reference to reject.
#[inline(never)]
fn centre_check(ctx: &mut Ctx, pieces: &[(usize, Xf)], centre: V3, wb: V3, cb: V3, sb: usize, ri: usize, why: u16, fired: &centre::Fired) {
    let tab = ctx.tab;
    let npre = ctx.gc_np;
    let chk = &mut ctx.cf.chk;
    chk.seen += 1;
    let take = if why != 0 {
        chk.cond += 1;
        for k in 0..4 { chk.sub[k] += (fired.forms >> k & 1) as u64; }
        chk.cond % ctx.cf.check == 0
    } else { (chk.seen - chk.cond) % ctx.cf.check == 0 };
    let n = pieces.len() + 1;
    if !take || n > 8 { return; }
    let x = &tab.pq[ri];
    let gens = [Xf::about_sc(centre, ctx.u, tab.sc[x.0]), Xf::about_sc(centre, wb, tab.sc[x.1])];
    let mut grp = Vec::new();
    from_recipe(&gens, &x.3, &mut grp);
    let (mut c, mut inr) = ([[0.0; 3]; 8], [0.0; 8]);
    for (i, &(sl, xl)) in pieces.iter().enumerate() { c[i] = xl.t; inr[i] = ctx.lib[sl].inr; }
    c[n - 1] = cb;
    inr[n - 1] = ctx.lib[sb].inr;
    let mut best = [[-1.0; 8]; 8];
    centre::direct(&grp, &c[..n], &inr[..n], &mut best);
    let b = n - 1;
    if why != 0 {
        let top = best.iter().flatten().cloned().fold(-1.0, f64::max);
        chk.dir += 1;
        if top > 0.0 { chk.room = chk.room.min(top); } else { chk.esc += 1; }
        let mut own = |k: usize, room: f64| { let o = &mut chk.own[k]; o.0 += 1; if room > 0.0 { o.2 = o.2.min(room); } else { o.1 += 1; } };
        if why & C_END != 0 { own(1, best[b][b]); }
        if why & C_SEED != 0 { own(2, best[0][b]); }
        for i in 1..b {
            let pre = i < npre;
            if fired.tab >> i & 1 == 1 { own(if pre { 0 } else { 3 }, best[i][i]); }
            if fired.own >> i & 1 == 1 { own(if pre { 4 } else { 5 }, best[i][i]); }
            if fired.seed >> i & 1 == 1 { own(if pre { 6 } else { 7 }, best[0][i]); }
            if fired.end >> i & 1 == 1 { own(8, best[i][b]); }
        }
    } else {
        chk.kept += 1;
        // what rejects it, the first of: a link's own image, a link and a copy of the seed, a
        // link and a copy of the end piece, the end piece and a copy of the seed, the end
        // piece's own image, the seed's own image, two different links
        let k = if (1..b).any(|i| best[i][i] > 0.0) { 1 } else if (1..b).any(|i| best[0][i] > 0.0) { 2 } else if (1..b).any(|i| best[i][b] > 0.0) { 3 }
            else if best[0][b] > 0.0 { 4 } else if best[b][b] > 0.0 { 5 } else if best[0][0] > 0.0 { 6 } else if (1..b).any(|i| (i + 1..b).any(|j| best[i][j] > 0.0)) { 7 } else { 0 };
        chk.krej[k] += 1;
    }
}

/// One end piece: entry `i` of `ax[n]` on the open face with frame `w`. `o`, `u` are the seed axis
/// (a point and the direction) in that frame, `cs` the cos of the angle between the two axes.
#[cfg_attr(feature = "prof", inline(never))]
fn entry(ctx: &mut Ctx, w: &Xf, o: V3, u: V3, n: usize, i: usize, cs: f64, pieces: &mut Vec<(usize, Xf)>) {
    let tab = ctx.tab;
    let c = cs.abs();
    {
        if !tab.cosset.iter().any(|x| (x - c).abs() < 1e-7) { return; }
        let e = &tab.ax[n][i];
        let nn = cross(u, e.w);
        let d = sub(e.p, o);
        if dot(d, nn).abs() > 1e-7 { return; }
        let bq = &e.bq[..e.nbq];
        if ctx.ordered && bq[0] >= 3 && e.solid < ctx.a { return; }
        let s = dot(cross(d, e.w), nn) / dot(nn, nn);
        let centre = scale(ctx.u, s);
        // a piece sitting on the centre gives a star of arms, not a shell; skip those
        let cb = w.ap(e.p);
        let db = dist(centre, cb);
        if s.abs() < 1e-6 || db < 1e-6 { return; }
        if s.abs() > ctx.maxrad || db > ctx.maxrad { return; }
        // centre strictly inside the seed piece: it would meet its own images
        if s > ctx.inside.0 && s < ctx.inside.1 { return; }
        let wb = mv(&w.r, e.w);
        // the end piece is placed only once one of its recipes gets past the centre filter
        let np = pieces.len();
        for pi in 0..ctx.pdiv.len() {
            let p = ctx.pdiv[pi];
            for &q in bq {
                let ri = match tab.pq.iter().position(|x| x.0 == p && x.1 == q && (x.2 - cs).abs() < 1e-7 && x.3.len() >= ctx.minorder) { Some(x) => x, None => continue };
                let rec = &tab.pq[ri].3;
                if s.abs() < seed_rex(ctx.lib[ctx.a].inr, p, rec.len()) - 1e-6 { ctx.seed_ov += 1; continue; }
                // The centre filter, icosahedral recipes only: a piece whose inscribed sphere must
                // meet that of one of its own images, of a copy of the seed or of a copy of the end
                // piece (centre.rs). Such a candidate is counted as `centre-overlap` in place of a
                // hit; without the filter it would have been rejected through inscribed spheres
                // (prefix-overlap, prefix-q, overlap-quick, overlap-centre or overlap-sphere).
                // `note`: under CENTRE_CHECK nothing is dropped and the tests that fired are
                // tallied against what becomes of the candidate.
                // `dead`, CENTRE_KEEPCACHE: a condemned candidate goes as far as filling its group
                // cache entry, as it would without the filter, and is dropped there. So does one
                // that could not be noted because the list of its chain node was full.
                let (mut note, mut dead) = (usize::MAX, false);
                if rec.len() == 60 && ctx.cf.tabs.is_some() {
                    let why = centre_filter(ctx, &pieces[..np], centre, wb, cs, s, db, cb, e.solid, ri, if ctx.cf.check > 0 { dot(d, nn).abs() / norm(nn) } else { 0.0 });
                    if ctx.cf.check > 0 { note = why as usize; } else if why != 0 && ctx.cf.time == 0 {
                        dead = (ctx.cf.mode == 1 || why & centre::C_FULL != 0) && ctx.share && tab.pqk[ri].1 > 0;
                        if !dead { ctx.cf.dropped += 1; continue; }
                    }
                }
                if !dead {
                    if pieces.len() == np { pieces.push((e.solid, w.mul(&e.xp))); }
                    ctx.hits += 1;
                    ctx.st.hits += 1;
                }
                let gens = [Xf::about_sc(centre, ctx.u, tab.sc[p]), Xf::about_sc(centre, wb, tab.sc[q])];
                // Many hits at one node generate the same group, and most die on what the chain
                // prefix does under it, whatever comes after. So that is worked out once per group.
                let m = tab.pqk[ri].1;
                // how many leading pieces the cache has shown not to overlap their own images
                let mut clean = 0;
                let mut cached = usize::MAX;
                let mut pkey: Option<[i64; 3]> = None;
                if ctx.share && m > 0 {
                    let key = group_key(tab, ctx.u, ctx.ex, ctx.ey, ri, s, wb, cs);
                    pkey = Some(key);
                    let gi = match ctx.gc.get(&key) {
                        Some(&i) => i as usize,
                        None => {
                            // The entry belongs to the first hit with this key, and the filter may
                            // have dropped that one: then it is filled from that hit's group, as
                            // the reference fills it, so every hit that is kept finds the cache
                            // the reference would have shown it.
                            let (gens, rec, centre) = match dropped_first(ctx, key) {
                                Some(k) => { let d = ctx.cf.log[k]; let (x, c0) = (&tab.pq[d.ri as usize], scale(ctx.u, d.s)); ([Xf::about_sc(c0, ctx.u, tab.sc[x.0]), Xf::about_sc(c0, d.wb, tab.sc[x.1])], &x.3, c0) }
                                None => (gens, rec, centre),
                            };
                            from_recipe(&gens, rec, &mut ctx.scratch.grp);
                            ctx.scratch.probe = true;
                            let res = validate::validate(ctx.lib, &pieces[..ctx.gc_np], centre, true, &mut ctx.scratch);
                            ctx.scratch.probe = false;
                            let verdict = match res { Err("overlap-centre") | Err("overlap-sphere") | Err("too-big") => 1, Err("q-prescreen") => 2, _ => 0 };
                            let g0 = ctx.gcg.len();
                            let (e0, s0) = (ctx.gcent.len(), ctx.gcstab.len());
                            if verdict != 1 || ctx.check { ctx.gcg.extend_from_slice(&ctx.scratch.grp); }
                            if verdict != 1 {
                                // keep the prefix orbit too, so hits with this group need not rebuild it
                                let (en, st) = ctx.scratch.snapshot();
                                ctx.gcent.extend_from_slice(en);
                                ctx.gcstab.extend_from_slice(st);
                            }
                            ctx.gce.push(GEnt { verdict, vs: ctx.scratch.vs, far: ctx.scratch.far, g0, gl: ctx.gcg.len() - g0, e0, el: ctx.gcent.len() - e0, s0, sl: ctx.gcstab.len() - s0 });
                            ctx.gc.insert(key, ctx.gce.len() as u32 - 1);
                            ctx.gce.len() - 1
                        }
                    };
                    if dead { ctx.cf.dropped += 1; continue; }
                    let ge = &ctx.gce[gi];
                    let grp = &ctx.gcg[ge.g0..ge.g0 + ge.gl];
                    if ctx.check {
                        let mut el = Vec::new();
                        from_recipe(&gens, rec, &mut el);
                        assert!(el.len() == grp.len() && el.iter().all(|a| grp.iter().any(|b| mclose(&a.r, &b.r, 1e-6) && dist(a.t, b.t) < 1e-6)), "group cache key is not canonical");
                    }
                    if ge.verdict == 1 { ctx.pre_ov += 1; if note != usize::MAX { ctx.cf.chk.tally(note, 0); } continue; }
                    clean = ctx.gc_np;
                    cached = gi;
                    if ge.verdict == 2 && ctx.screen && pieces[ctx.gc_np..].iter().all(|(s, x)| validate::extra_clear(ctx.lib, *s, x, centre, grp, ge.vs, ge.far)) { ctx.pre_q += 1; if note != usize::MAX { ctx.cf.chk.tally(note, 1); } continue; }
                }
                if quick(ctx.lib, &gens, pieces, clean) { ctx.st.quick += 1; if note != usize::MAX { ctx.cf.chk.tally(note, 2); } continue; }
                let t0 = std::time::Instant::now();
                let mut res = Err("retry");
                if cached != usize::MAX && ctx.screen {
                    // screens only, on the cached group and prefix orbit
                    let ge = &ctx.gce[cached];
                    ctx.scratch.grp.clear();
                    ctx.scratch.grp.extend_from_slice(&ctx.gcg[ge.g0..ge.g0 + ge.gl]);
                    ctx.scratch.load_prefix(ctx.gc_np, &ctx.gcent[ge.e0..ge.e0 + ge.el], &ctx.gcstab[ge.s0..ge.s0 + ge.sl]);
                    res = validate::validate(ctx.lib, pieces, centre, true, &mut ctx.scratch);
                    ctx.scratch.pre_np = 0;
                }
                if let Err("retry") = res {
                    from_recipe(&gens, rec, &mut ctx.scratch.grp);
                    ctx.scratch.clean = clean;
                    res = validate::validate(ctx.lib, pieces, centre, ctx.screen, &mut ctx.scratch);
                    ctx.scratch.clean = 0;
                }
                let ns = t0.elapsed().as_nanos() as u64;
                ctx.st.val_ns += ns;
                if note != usize::MAX { ctx.cf.chk.tally(note, centre::outcome(&res)); }
                if let Err(r) = &res { let k = RNAMES.iter().position(|x| x == r).unwrap_or(11); ctx.st.r[k] += 1; ctx.st.rns[k] += ns; }
                // with a key list, a placement counts if it is listed, and is written under the listed key
                let pkey = match (pkey, ctx.partials) {
                    (Some(k), true) => {
                        let sh = ctx.shared.lock().unwrap();
                        match &sh.pkeys {
                            None => Some(k),
                            Some(set) => {
                                let mut hit = None;
                                for d1 in -1..=1i64 { for d2 in -1..=1i64 { let q = [ctx.a as i64, ctx.ai as i64, k[0], k[1] + d1, k[2] + d2]; if set.contains(&q) { hit = Some([k[0], k[1] + d1, k[2] + d2]); } } }
                                hit
                            }
                        }
                    }
                    _ => None,
                };
                if let (true, Some(k)) = (ctx.partials, pkey) {
                    // free of collisions, toroid or not: material for a second chain orbit
                    let cls = match &res { Ok(r) => if r.a_viol == 0 && r.q_ok { "raqt" } else { "valid" }, Err(e) if ["face3", "nonmanifold", "pinch", "disconnected", "euler", "genus0"].contains(e) => *e, _ => "" };
                    if !cls.is_empty() {
                        let mut d = ctx.desc.join(" > ");
                        for &(ls, lg, lk, lh) in &ctx.pend { d.push_str(&format!(" > {}[f{} k{} > f{}]", ctx.lib[ls].name, lg, lk, lh)); }
                        d.push_str(&format!(" > {}[f{} k{} ax{}]", ctx.lib[e.solid].name, e.face, e.k, e.order));
                        let rj: Vec<String> = pieces.iter().map(|(s, x)| format!("{} {}", s, combine::xf_txt(x))).collect();
                        let line = format!("{}\t{}\t{}\t{}\t{}\t{}\t{:.17e} {:.17e} {:.17e}\t{} {}\t{}\t{}", ctx.a, ctx.ai, k[0], k[1], k[2], cls, centre[0], centre[1], centre[2],
                            combine::xf_txt(&gens[0]), combine::xf_txt(&gens[1]), rj.join(";"), d);
                        writeln!(ctx.shared.lock().unwrap().part.as_mut().unwrap(), "{}", line).unwrap();
                    }
                }
                if res.is_ok() {
                    for &(ls, lg, lk, lh) in &ctx.pend { ctx.desc.push(format!("{}[f{} k{} > f{}]", ctx.lib[ls].name, lg, lk, lh)); }
                    ctx.desc.push(format!("{}[f{} k{} ax{}]", ctx.lib[e.solid].name, e.face, e.k, e.order));
                    let reps: Vec<(usize, Xf)> = pieces.clone();
                    record(ctx, &reps, &gens, centre, res);
                    ctx.desc.pop();
                    for _ in 0..ctx.pend.len() { ctx.desc.pop(); }
                } else if let Err(r) = res { *ctx.reasons.entry(r).or_insert(0) += 1; }
            }
        }
        pieces.truncate(np);
    }
}

/// True if no chain through this new link can survive, so the whole subtree is skipped. All
/// three tests are ones every candidate below would fail later anyway:
/// the link is too far from the seed axis (--max-radius); its inscribed sphere overlaps that of
/// an earlier chain piece; or, for every usable rotation about the seed axis, it overlaps an
/// image of a chain piece (the same test as the quick reject, done before the subtree is built).
#[cfg_attr(feature = "prof", inline(never))]
fn prune(ctx: &Ctx, sl: usize, cl: V3, pieces: &[(usize, Xf)]) -> bool {
    let u = ctx.u;
    let off = sub(cl, scale(u, dot(cl, u)));
    if dot(off, off) > ctx.maxrad * ctx.maxrad { return true; }
    let il = ctx.lib[sl].inr;
    for &(s, x) in pieces {
        let r = il + ctx.lib[s].inr - 1e-4;
        let d = sub(cl, x.t);
        let d2 = dot(d, d);
        if d2 > 1e-10 && d2 < r * r { return true; }
    }
    if ctx.axrot.is_empty() { return false; }
    'rot: for g in &ctx.axrot {
        // the link against its own image
        let c = mv(g, cl);
        let d = sub(c, cl);
        let d2 = dot(d, d);
        let r = 2.0 * il - 1e-4;
        if d2 > 1e-10 && d2 < r * r { continue 'rot; }
        for &(s, x) in pieces {
            let r = il + ctx.lib[s].inr - 1e-4;
            // image of the link against the piece, and image of the piece against the link
            let d = sub(c, x.t);
            let d2 = dot(d, d);
            if d2 > 1e-10 && d2 < r * r { continue 'rot; }
            let d = sub(mv(g, x.t), cl);
            let d2 = dot(d, d);
            if d2 > 1e-10 && d2 < r * r { continue 'rot; }
        }
        return false;
    }
    true
}

/// Second half of `join`: the surviving (link, end piece) pairs, link by link, through the exact tests.
#[cfg_attr(feature = "prof", inline(never))]
fn join_apply(ctx: &mut Ctx, w: &Xf, list: &[Link], cand: &[(u32, u32)], pieces: &mut Vec<(usize, Xf)>) {
    let tab = ctx.tab;
    let mut i = 0;
    while i < cand.len() {
        let li = cand[i].0;
        let mut j = i;
        while j < cand.len() && cand[j].0 == li { j += 1; }
        let l = &list[li as usize];
        let xl = w.mul(&l.xp);
        if prune(ctx, l.solid, xl.t, pieces) { ctx.pruned += 1; i = j; continue; }
        pieces.push((l.solid, xl));
        // the link's part of the chain description is only written out if a result needs it
        ctx.pend.push((l.solid, l.g, l.k, l.h));
        let w2 = w.mul(&l.exit);
        let wi2 = w2.inv();
        let (o2, u2) = (wi2.t, mv(&wi2.r, ctx.u));
        for k in i..j {
            let ei = cand[k].1 as usize;
            let cs = dot(u2, tab.ax[l.hn][ei].w);
            if !tab.cosbin[(cs.abs() * 4096.0) as usize] { continue; }
            entry(ctx, &w2, o2, u2, l.hn, ei, cs, pieces);
        }
        ctx.pend.pop();
        pieces.pop();
        i = j;
    }
}

/// The last chain level, without visiting every link. Gives exactly what one more level of
/// `dfs` would: the same (link, end piece) pairs reach `entry` in the same order. Links that
/// share an exit rotation see the seed axis in the same direction, so the direction table of the
/// exit polygon is scanned once per rotation class; only the few pairs whose axes make an
/// allowed angle and are coplanar (loose tolerances here, the exact ones in `entry`) go further.
///
/// This is the scan half: the surviving pairs, sorted, are left in `out`. `kind` picks the
/// table: 0 the through links, 1 all links, 1 + j the compound links with j through links
/// (`Compound`). The scan is the same for all of them; a compound row stands where a link does,
/// with its composite exit transform, and the pairs are (row, end piece).
#[cfg_attr(feature = "prof", inline(never))]
fn scan(ctx: &mut Ctx, w: &Xf, n: usize, kind: usize, out: &mut Vec<(u32, u32)>) {
    let tab = ctx.tab;
    let (classes, pt) = if kind < 2 { (&tab.rc[kind][n], &tab.pt[kind][n]) } else { (&tab.at[kind - 2].rc[n], &tab.at[kind - 2].pt[n]) };
    let t0 = ctx.watch.then(std::time::Instant::now);
    let wi = w.inv();
    let o = wi.t;
    let u = mv(&wi.r, ctx.u);
    let mut bins = std::mem::take(&mut ctx.bins);
    let ssym: &[bool; 65536] = &ctx.ssym;
    let scos = std::mem::take(&mut ctx.scos);
    let sqm = std::mem::take(&mut ctx.sqm);
    let srex = std::mem::take(&mut ctx.srex);
    let (maxrad, inside, ordered, seed) = (ctx.maxrad, ctx.inside, ctx.ordered, ctx.a);
    let mut cand = std::mem::take(out);
    cand.clear();
    // one vector pass over the merged directions, straight in this node's frame
    let [px, py, pz] = &pt.w;
    let work = pt.n as u64;
    // everything behind one merged direction: its (class, direction) pairs, the exact angle test,
    // then coplanarity
    let point = |pi: usize, cand: &mut Vec<(u32, u32)>| {
        for &(c, d) in &pt.mem[pt.start[pi] as usize..pt.start[pi + 1] as usize] {
            let (rc, d) = (&classes[c as usize], d as usize);
            // the seed axis direction in the exit frame: transpose(r) * u
            let ul = [u[0] * rc.r[0][0] + u[1] * rc.r[1][0] + u[2] * rc.r[2][0], u[0] * rc.r[0][1] + u[1] * rc.r[1][1] + u[2] * rc.r[2][1], u[0] * rc.r[0][2] + u[1] * rc.r[1][2] + u[2] * rc.r[2][2]];
            let ud = &tab.ud[rc.hn];
            // the exact angle test (the bins are coarse), then coplanarity on compact copies
            let wd = [ud.w[0][d], ud.w[1][d], ud.w[2][d]];
            let cs = dot(ul, wd);
            let (qmask, rex) = match scos.iter().position(|c| (c - cs).abs() < 1e-6) { Some(i) => (sqm[i], srex[i] - 2e-6), None => continue };
            let nn = cross(ul, wd);
            let nn2 = dot(nn, nn);
            let (l0, l1) = (ud.lstart[d] as usize, ud.lstart[d + 1] as usize);
            for (k, &li) in rc.links.iter().enumerate() {
                // the seed axis point in this link's exit frame
                let t = sub(o, rc.t[k]);
                let ol = [t[0] * rc.r[0][0] + t[1] * rc.r[1][0] + t[2] * rc.r[2][0], t[0] * rc.r[0][1] + t[1] * rc.r[1][1] + t[2] * rc.r[2][1], t[0] * rc.r[0][2] + t[1] * rc.r[1][2] + t[2] * rc.r[2][2]];
                let h = dot(ol, nn);
                for l in l0..l1 {
                    // one test per axis line: coplanar with the seed axis, and the centre they
                    // meet at within the limits `entry` will apply (looser here, exact there)
                    if (dot(ud.lp[l], nn) - h).abs() >= 1e-5 { continue; }
                    let sc = dot(cross(sub(ud.lp[l], ol), wd), nn) / nn2;
                    if sc.abs() < rex || sc.abs() < 5e-7 || sc.abs() > maxrad + 1e-6 || (sc > inside.0 + 1e-6 && sc < inside.1 - 1e-6) { continue; }
                    for m in ud.lent[l] as usize..ud.lent[l + 1] as usize {
                        // the entry must have an axis order some recipe accepts at this angle,
                        // and pass the seed-ordering rule
                        if ud.qm[m] & qmask == 0 || (ordered && ud.ge3[m] && (ud.solid[m] as usize) < seed) { continue; }
                        cand.push((li, ud.ent[m]));
                    }
                }
            }
        }
    };
    if let Some(g) = &pt.grid {
        // Large tables are sorted into cells of a cube-map grid. The angle bin of a cell's centre,
        // against the allowed bins widened by the cell's size, says whether any direction in the
        // cell can be at an allowed angle; only those cells are opened.
        let sd: &[bool; 65536] = &ctx.sdil[g.lvl];
        let uf = [u[0] as f32, u[1] as f32, u[2] as f32];
        let sabs: Vec<f32> = scos.iter().map(|c| c.abs() as f32).collect();
        bins.resize(g.c[0].len(), 0);
        simd::bins(u, &g.c[0], &g.c[1], &g.c[2], &mut bins);
        for (ci, ch) in bins.chunks_exact(simd::W).enumerate() {
            if !ch.iter().fold(false, |a, &b| a | sd[b as usize & 0xffff]) { continue; }
            for ce in ci * simd::W..((ci + 1) * simd::W).min(g.n) {
                if !sd[bins[ce] as usize & 0xffff] { continue; }
                for pi in g.start[ce] as usize..g.start[ce + 1] as usize {
                    let (qb, qi) = (&g.p[pi / simd::W], pi % simd::W);
                    let q = [qb[0][qi], qb[1][qi], qb[2][qi]];
                    let c = uf[0] * q[0] + uf[1] * q[1] + uf[2] * q[2];
                    let b = ((c + 1.0) * 4096.0) as i32;
                    // the bins are coarse; single precision is already enough to drop nearly all
                    // of their false matches before the exact test touches the full table
                    if ssym[b as usize & 0xffff] && sabs.iter().any(|s| (s - c.abs()).abs() < 2e-5) { point(pi, &mut cand); }
                }
            }
        }
    } else {
        // one vector pass over the merged directions, straight in this node's frame
        bins.resize(px.len(), 0);
        simd::bins(u, px, py, pz, &mut bins);
        for (ci, ch) in bins.chunks_exact(simd::W).enumerate() {
            // one branch per chunk: almost every chunk has no direction at an allowed angle
            if !ch.iter().fold(false, |a, &b| a | ssym[b as usize & 0xffff]) { continue; }
            for pi in ci * simd::W..((ci + 1) * simd::W).min(pt.n) {
                if ssym[bins[pi] as usize & 0xffff] { point(pi, &mut cand); }
            }
        }
    }
    ctx.tests += work;
    ctx.st.tests += work;
    ctx.st.calls += 1;
    if ctx.st.calls & 0xff == 0 { ctx.st.flush(); }
    cand.sort_unstable();
    if let Some(t) = t0 { ctx.st.scan_ns += t.elapsed().as_nanos() as u64; }
    *out = cand;
    ctx.bins = bins;
    ctx.scos = scos;
    ctx.sqm = sqm;
    ctx.srex = srex;
}

/// One more link, then the end piece: the scan, then the exact tests on what it found. `mi` is
/// the scan engine's memo node for this chain node, or `scan::NONE` for the scan above.
fn join(ctx: &mut Ctx, w: &Xf, n: usize, kind: usize, pieces: &mut Vec<(usize, Xf)>, mi: usize) {
    let mut cand = std::mem::take(&mut ctx.cand);
    if mi == scan::NONE { scan(ctx, w, n, kind, &mut cand); } else { scan::mscan(ctx, mi, kind, w, n, &mut cand); }
    let t0 = ctx.watch.then(std::time::Instant::now);
    join_apply(ctx, w, if kind == 0 { &ctx.tab.thru[n] } else { &ctx.tab.links[n] }, &cand, pieces);
    if let Some(t) = t0 { ctx.st.apply_ns += t.elapsed().as_nanos() as u64; }
    ctx.cand = cand;
}

/// Suffix join: everything below a node that may still use exactly one arbitrary link, with `r`
/// more links of depth, without looping over that link. `dfs` would loop over every link X here
/// and walk the through links below each; nearly all of that finds nothing. Instead one scan per
/// length answers "X, then j through links, then an end piece" for all X at once (the all-links
/// table for j = 0, compound level j above that), and only the X that have candidates are
/// visited. Through links are still walked: one arbitrary link is left to spend below them.
///
/// The hits come out exactly as from `dfs`, one for one and in the same order, and the group
/// cache is reset at the same chain nodes (`replay`), so every hit meets the cache state it
/// would have met there. Nothing recorded and no count of what happens to a hit depends on
/// which of the two ran. Only the counts of pruned links and of seed overlaps differ: links
/// without candidates are never looked at, and a scan drops some seed overlaps unseen.
///
/// `mi` is the scan engine's memo node for this chain node (`scan::NONE`: the scans of `scan`).
/// Nodes with the same rotation share one, and their children through the same through link
/// share a child of it.
fn visit(ctx: &mut Ctx, w: &Xf, n: usize, r: usize, pieces: &mut Vec<(usize, Xf)>, mi: usize) {
    test(ctx, w, n, pieces);
    if r == 0 { return; }
    if r == 1 { join(ctx, w, n, 1, pieces, mi); return; }
    let tab = ctx.tab;
    if r - 1 > tab.at.len() {
        // A compound level this node needs was not built (--table-mem): the loop of `dfs`. Below
        // a through link the one arbitrary link is still to come; below any other, none.
        let mut nt = 0;
        for l in &tab.links[n] {
            let ti = nt;
            nt += l.through as usize;
            let xl = w.mul(&l.xp);
            if prune(ctx, l.solid, xl.t, pieces) { ctx.pruned += 1; continue; }
            pieces.push((l.solid, xl));
            ctx.desc.push(format!("{}[f{} k{} > f{}]", ctx.lib[l.solid].name, l.g, l.k, l.h));
            if l.through {
                let (km, own) = ctx.eng.kid(mi, ti, tab.thru[n].len());
                visit(ctx, &w.mul(&l.exit), l.hn, r - 1, pieces, km);
                if own { ctx.eng.release(km); }
            } else { dfs(ctx, &w.mul(&l.exit), l.hn, ctx.maxdepth + 1 - r, 0, pieces); }
            ctx.desc.pop();
            pieces.pop();
        }
        return;
    }
    // cs[j]: the (row, end piece) pairs with j through links after X, sorted; rows of one level
    // are in the order of (X, T1, .., Tj), so the pairs of one X are together on every level
    let mut cs = ctx.pool.pop().unwrap_or_default();
    if cs.len() < r { cs.resize_with(r, Vec::new); }
    for j in 0..r { if mi == scan::NONE { scan(ctx, w, n, 1 + j, &mut cs[j]); } else { scan::mscan(ctx, mi, 1 + j, w, n, &mut cs[j]); } }
    // the all-links table also holds the through links; an end piece straight on one of those is
    // found by `test` when that child is visited
    cs[0].retain(|c| !tab.links[n][c.0 as usize].through);
    let (t0, mut kids) = (ctx.watch.then(std::time::Instant::now), std::time::Duration::ZERO);
    let first = |j: usize, c: (u32, u32)| if j == 0 { c.0 } else { tab.at[j - 1].rows[n][c.0 as usize * (j + 1)] };
    let thix = &tab.thix[n];
    let (mut lo, mut ti) = ([0usize; MAXLV], 0);
    loop {
        // the next arbitrary link that has candidates, in list order
        let mut xi = u32::MAX;
        for j in 0..r { if lo[j] < cs[j].len() { xi = xi.min(first(j, cs[j][lo[j]])); } }
        // first the through links that come before it in the list (at the end, all that remain)
        while ti < thix.len() && thix[ti] < xi {
            let l = &tab.thru[n][ti];
            ti += 1;
            let xl = w.mul(&l.xp);
            if prune(ctx, l.solid, xl.t, pieces) { ctx.pruned += 1; continue; }
            pieces.push((l.solid, xl));
            ctx.desc.push(format!("{}[f{} k{} > f{}]", ctx.lib[l.solid].name, l.g, l.k, l.h));
            let tk = ctx.watch.then(std::time::Instant::now);
            let (km, own) = ctx.eng.kid(mi, ti - 1, tab.thru[n].len());
            visit(ctx, &w.mul(&l.exit), l.hn, r - 1, pieces, km);
            if own { ctx.eng.release(km); }
            if let Some(t) = tk { kids += t.elapsed(); }
            ctx.desc.pop();
            pieces.pop();
        }
        if xi == u32::MAX { break; }
        let mut hi = lo;
        for j in 0..r { while hi[j] < cs[j].len() && first(j, cs[j][hi[j]]) == xi { hi[j] += 1; } }
        let l = &tab.links[n][xi as usize];
        let xl = w.mul(&l.xp);
        if prune(ctx, l.solid, xl.t, pieces) { ctx.pruned += 1; } else {
            pieces.push((l.solid, xl));
            // X and the links below it are only described if a result needs it (`pend`)
            ctx.pend.push((l.solid, l.g, l.k, l.h));
            replay(ctx, &w.mul(&l.exit), n, l.hn, 0, r - 1, &cs, lo, hi, pieces);
            ctx.pend.pop();
            pieces.pop();
        }
        lo = hi;
    }
    if let Some(t) = t0 { ctx.st.apply_ns += t.elapsed().saturating_sub(kids).as_nanos() as u64; }
    ctx.pool.push(cs);
}

/// The candidates below one arbitrary link, through the exact tests in the order of `dfs`. We are
/// at the chain node after that link and `m` through links: `w`, `hn` are the frame and polygon
/// of its open face, `rho` >= 1 the depth left, and `cs[j][lo[j]..hi[j]]` the candidates of each
/// level that begin with the links so far (`n0` is the polygon their rows are filed under).
/// `dfs` does three things at such a node, and so does this: `test` (a fresh group cache, then
/// the end pieces directly on the node: level m); at the last level the join over the through
/// links, which shares that cache (level m + 1); otherwise one child per through link.
fn replay(ctx: &mut Ctx, w: &Xf, n0: usize, hn: usize, m: usize, rho: usize, cs: &[Vec<(u32, u32)>], lo: [usize; MAXLV], hi: [usize; MAXLV], pieces: &mut Vec<(usize, Xf)>) {
    let tab = ctx.tab;
    if !ctx.gce.is_empty() { ctx.gc.clear(); ctx.gce.clear(); ctx.gcg.clear(); ctx.gcent.clear(); ctx.gcstab.clear(); }
    ctx.gc_np = pieces.len();
    ctx.cf.node();
    if lo[m] < hi[m] {
        let wi = w.inv();
        let (o, u) = (wi.t, mv(&wi.r, ctx.u));
        for &(_, ei) in &cs[m][lo[m]..hi[m]] {
            let c = dot(u, tab.ax[hn][ei as usize].w);
            if !tab.cosbin[(c.abs() * 4096.0) as usize] { continue; }
            entry(ctx, w, o, u, hn, ei as usize, c, pieces);
        }
    }
    // the through link that comes next in a row of level j
    let next = |j: usize, c: (u32, u32)| tab.at[j - 1].rows[n0][c.0 as usize * (j + 1) + m + 1];
    let mut lo = lo;
    loop {
        let mut t = u32::MAX;
        for j in m + 1..=m + rho { if lo[j] < hi[j] { t = t.min(next(j, cs[j][lo[j]])); } }
        if t == u32::MAX { break; }
        let mut h2 = lo;
        for j in m + 1..=m + rho { while h2[j] < hi[j] && next(j, cs[j][h2[j]]) == t { h2[j] += 1; } }
        let l = &tab.thru[hn][t as usize];
        let xl = w.mul(&l.xp);
        if prune(ctx, l.solid, xl.t, pieces) { ctx.pruned += 1; lo = h2; continue; }
        pieces.push((l.solid, xl));
        ctx.pend.push((l.solid, l.g, l.k, l.h));
        let w2 = w.mul(&l.exit);
        if rho == 1 {
            let wi2 = w2.inv();
            let (o2, u2) = (wi2.t, mv(&wi2.r, ctx.u));
            for &(_, ei) in &cs[m + 1][lo[m + 1]..h2[m + 1]] {
                let c = dot(u2, tab.ax[l.hn][ei as usize].w);
                if !tab.cosbin[(c.abs() * 4096.0) as usize] { continue; }
                entry(ctx, &w2, o2, u2, l.hn, ei as usize, c, pieces);
            }
        } else { replay(ctx, &w2, n0, l.hn, m + 1, rho - 1, cs, lo, h2, pieces); }
        ctx.pend.pop();
        pieces.pop();
        lo = h2;
    }
}

fn dfs(ctx: &mut Ctx, w: &Xf, n: usize, depth: usize, any_left: usize, pieces: &mut Vec<(usize, Xf)>) {
    test(ctx, w, n, pieces);
    if depth >= ctx.maxdepth { return; }
    if ctx.join && depth + 1 == ctx.maxdepth { join(ctx, w, n, (any_left != 0) as usize, pieces, scan::NONE); return; }
    if ctx.eng.on && any_left != 0 { return dfs_cls(ctx, w, n, depth, any_left, pieces); }
    let tab = ctx.tab;
    let list = if any_left == 0 { &tab.thru[n] } else { &tab.links[n] };
    for (li, l) in list.iter().enumerate() {
        if depth == 0 && li % G_SAMPLE[0].load(Ordering::Relaxed) != G_SAMPLE[1].load(Ordering::Relaxed) { continue; }
        let xl = w.mul(&l.xp);
        if prune(ctx, l.solid, xl.t, pieces) { ctx.pruned += 1; continue; }
        pieces.push((l.solid, xl));
        ctx.desc.push(format!("{}[f{} k{} > f{}]", ctx.lib[l.solid].name, l.g, l.k, l.h));
        let left = if l.through { any_left } else { any_left - 1 };
        // one arbitrary link left below this child: the suffix join takes over
        if ctx.suffix && left == 1 { visit(ctx, &w.mul(&l.exit), l.hn, ctx.maxdepth - depth - 1, pieces, scan::NONE); }
        else { dfs(ctx, &w.mul(&l.exit), l.hn, depth + 1, left, pieces); }
        ctx.desc.pop();
        pieces.pop();
    }
}

/// The link loop of `dfs` for the scan engine: the same children, one rotation class of links
/// at a time. The children of a class see the seed axis in the same direction, so their scans
/// share one memo node (and its children, for what lies below a through link); it lives while
/// the class is worked on. Within a class the links come in list order, and each child is
/// handled as `dfs` handles it, so what happens at any one chain node is unchanged; only the
/// order in which the children of this node are taken differs from the list.
fn dfs_cls(ctx: &mut Ctx, w: &Xf, n: usize, depth: usize, any_left: usize, pieces: &mut Vec<(usize, Xf)>) {
    let tab = ctx.tab;
    let list = &tab.links[n];
    let (sk, sr) = if depth == 0 { (G_SAMPLE[0].load(Ordering::Relaxed), G_SAMPLE[1].load(Ordering::Relaxed)) } else { (1, 0) };
    // links of depth left below a child
    let r = ctx.maxdepth - depth - 1;
    for c in &tab.rc[1][n] {
        let mark = ctx.eng.mark();
        let mut mi = scan::NONE;
        for &li in &c.links {
            let li = li as usize;
            if li % sk != sr { continue; }
            let l = &list[li];
            let xl = w.mul(&l.xp);
            if prune(ctx, l.solid, xl.t, pieces) { ctx.pruned += 1; continue; }
            pieces.push((l.solid, xl));
            ctx.desc.push(format!("{}[f{} k{} > f{}]", ctx.lib[l.solid].name, l.g, l.k, l.h));
            let left = if l.through { any_left } else { any_left - 1 };
            ctx.ord.push(li as u32);
            // A child the suffix join takes over, or one at the last level, where `dfs` would
            // test it and join once over all links: both are a `visit`.
            if (ctx.suffix && left == 1) || (r == 1 && left >= 1) {
                if mi == scan::NONE { mi = ctx.eng.root(); }
                visit(ctx, &w.mul(&l.exit), l.hn, r, pieces, mi);
            } else { dfs(ctx, &w.mul(&l.exit), l.hn, depth + 1, left, pieces); }
            ctx.ord.pop();
            ctx.desc.pop();
            pieces.pop();
        }
        ctx.eng.release(mark);
    }
}

/// `--hull`: what the pinned search needs besides the tables. `lines[n]` are the distinct axis
/// lines of `ax[n]` (a point and the direction), in the order of `ud[n].lp`.
/// `keys[n]` holds, for every such line, its distance from the centre of the face and the |cos| of its
/// angle to the face normal, in steps of 1e-5 with the neighbouring cells; `dmax2[n]` is the largest
/// squared distance. A group axis that is the axis of an end piece on a face must show one of these pairs.
struct Pin { hull: pin::Hull, lines: Vec<Vec<[f64; 6]>>, keys: Vec<HashSet<(i64, i64), std::hash::BuildHasherDefault<validate::Fx>>>, dmax2: Vec<f64>, ordered: bool, loose: bool, cover: bool, gens: [Xf; 2], skip: u32, struts: bool }
const PNAMES: [&str; 12] = ["pin-nodes", "pin-placements", "pin-pruned-radius", "pin-pruned-chain", "pin-pruned-hull", "pin-pruned-orbit", "pin-closed", "pin-end-pruned", "pin-poses", "pin-subseeds", "pin-uncovered", "pin-poses-dead"];

/// Pinned search: 0 if the piece may be part of a toroid with the given hull and group, else why
/// not: 2 = too far from the seed axis (--max-radius, links only), 3 = its inscribed sphere
/// overlaps a chain piece, 4 = it has a point outside the hull, 5 = its inscribed sphere overlaps
/// an image of itself or of a chain piece under one of the 59 rotations, or the centre lies
/// strictly inside it. Each is a case `validate` rejects, or a piece no toroid with this hull has.
fn prune_pin(ctx: &Ctx, pin: &Pin, sl: usize, xl: &Xf, pieces: &[(usize, Xf)], link: bool) -> usize {
    let cl = xl.t;
    if link {
        let u = ctx.u;
        let off = sub(cl, scale(u, dot(cl, u)));
        if dot(off, off) > ctx.maxrad * ctx.maxrad { return 2; }
    }
    let s = &ctx.lib[sl];
    for &(s2, x) in pieces {
        let r = s.inr + ctx.lib[s2].inr - 1e-4;
        let d = sub(cl, x.t);
        let d2 = dot(d, d);
        if d2 > 1e-10 && d2 < r * r { return 3; }
    }
    if pin.skip & 1 == 0 && pin.hull.outside(ctx.lib, sl, xl) { return 4; }
    if pin.skip & 2 == 0 && pin.hull.orbit_overlap(ctx.lib, cl, s.inr, pieces) { return 5; }
    if dot(cl, cl) < s.radius * s.radius {
        let o = mv(&mt(&xl.r), scale(cl, -1.0));
        if norm(o) > 1e-6 && (0..s.faces.len()).all(|f| dot(s.fnorm[f], sub(o, s.v[s.faces[f][0]])) < -1e-6) { return 5; }
    }
    0
}

/// Pinned search: a chain from the pinned piece through its face `face` that ends in a piece on a
/// group axis: `pieces` are its links and then the end piece, `stack` the links as in `Ctx::pstack`,
/// `used` how many of the links are not through links, (`n`, `i`) the end piece's entry in `ax`,
/// `wb` its axis direction, `qg` the order of the group axis it lies on.
#[derive(Clone)]
struct Arm { face: usize, used: usize, pieces: Vec<(usize, Xf)>, stack: Vec<(usize, usize, usize, usize)>, n: usize, i: usize, wb: V3, qg: usize }
/// The arms of the last pinned piece worked on (seed solid, axis, pose number), shared by the seeds
/// that differ only in their exit face.
static ARMS: Mutex<Option<((usize, usize, usize), std::sync::Arc<Vec<Arm>>)>> = Mutex::new(None);

/// Pinned search: validate one closed candidate and record it. `ax` names the two on-axis pieces whose
/// axes generate the group, as (recipe, point and direction and order of the first, of the second).
/// The group handed to `validate` is generated by those two axes about the point where they meet,
/// as in the open search: the pose comes from hull vertices given to nine decimals, and `validate`
/// has tests finer than that. Without `ax` the fixed group is used; it serves the pruning in any case.
fn close_pin(ctx: &mut Ctx, pin: &Pin, reps: &[(usize, Xf)], ax: Option<(usize, V3, V3, usize, V3, V3, usize)>, desc: Vec<String>) {
    let tab = ctx.tab;
    // a toroid inside the hull has this hull exactly when it has a vertex in every vertex orbit
    let cov = reps.iter().fold(0u64, |m, (s, x)| m | pin.hull.cover(ctx.lib, *s, x)) == pin.hull.all();
    if pin.cover && !cov { ctx.pn[10] += 1; return; }
    ctx.hits += 1;
    ctx.st.hits += 1;
    let mut centre = [0.0; 3];
    let mut gens = pin.gens;
    ctx.scratch.grp.clear();
    match ax {
        Some((ri, pa, wa, p, pb, wb, q)) if pin.skip & 16 == 0 => {
            let nn = cross(wa, wb);
            centre = add(pa, scale(wa, dot(cross(sub(pb, pa), wb), nn) / dot(nn, nn)));
            gens = [Xf::about_sc(centre, wa, tab.sc[p]), Xf::about_sc(centre, wb, tab.sc[q])];
            from_recipe(&gens, &tab.pq[ri].3, &mut ctx.scratch.grp);
        }
        _ => ctx.scratch.grp.extend_from_slice(&pin.hull.grp),
    }
    let t0 = std::time::Instant::now();
    let res = validate::validate(ctx.lib, reps, centre, ctx.screen, &mut ctx.scratch);
    let ns = t0.elapsed().as_nanos() as u64;
    ctx.st.val_ns += ns;
    if let Ok(r) = &res { if r.a_viol == 0 && r.q_ok { *ctx.reasons.entry(if cov && (r.rcirc - pin.hull.rc).abs() < 1e-5 { "pin-raqt-on-hull" } else { "pin-raqt-other-hull" }).or_insert(0) += 1; } }
    match res {
        Err(r) => { let k = RNAMES.iter().position(|x| *x == r).unwrap_or(11); ctx.st.r[k] += 1; ctx.st.rns[k] += ns; *ctx.reasons.entry(r).or_insert(0) += 1; }
        Ok(_) => {
            let nd = ctx.desc.len();
            ctx.desc.extend(desc);
            record(ctx, reps, &gens, centre, res);
            ctx.desc.truncate(nd);
        }
    }
}

/// Pinned search, one end piece: entry `i` of `ax[n]` on the open face with frame `w`; its axis
/// line passes through the centre. The chain closes if that line is an axis of the group of a
/// matching order.
fn entry_pin(ctx: &mut Ctx, pin: &Pin, w: &Xf, n: usize, i: usize, any_left: usize, pieces: &mut Vec<(usize, Xf)>) {
    let tab = ctx.tab;
    let e = &tab.ax[n][i];
    let wb = mv(&w.r, e.w);
    let qg = match pin.hull.axis_order(wb) { Some(q) => q, None => return };
    let bq = &e.bq[..e.nbq];
    // as in the open search the end axis is used with an order from `bq`; --pin-loose takes any
    // group axis whose order divides the order of the end piece's axis
    if !(if pin.loose { e.order % qg == 0 } else { bq.contains(&qg) }) { return; }
    let xb = w.mul(&e.xp);
    let db = norm(xb.t);
    if db < 1e-6 || db > ctx.maxrad { return; }
    let gord = pin.hull.grp.len();
    let recipe = |p: usize, q: usize, c: f64| tab.pq.iter().position(|x| x.0 == p && x.1 == q && (x.2 - c).abs() < 1e-7 && x.3.len() >= gord);
    let ldesc = |st: &[(usize, usize, usize, usize)], es: usize, ef: usize, ek: usize, eo: usize| -> Vec<String> {
        let mut d: Vec<String> = st.iter().map(|&(ls, lg, lk, lh)| format!("{}[f{} k{} > f{}]", ctx.lib[ls].name, lg, lk, lh)).collect();
        d.push(format!("{}[f{} k{} ax{}]", ctx.lib[es].name, ef, ek, eo));
        d
    };
    if ctx.collect {
        // an arm for the two-arm search: no condition between the pinned piece and this end
        if prune_pin(ctx, pin, e.solid, &xb, pieces, false) != 0 { return; }
        let mut ps = pieces[1..].to_vec();
        ps.push((e.solid, xb));
        ctx.newarms.push(Arm { face: ctx.aface, used: ctx.anytot - any_left, pieces: ps, stack: ctx.pstack.clone(), n, i, wb, qg });
        return;
    }
    let cs = dot(ctx.u, wb);
    let p = ctx.pp;
    // one arm: the pinned piece is the seed. As in the open search its axis and the end axis must
    // generate the whole group (--pin-loose: not asked; the orbit is taken under the whole group anyway).
    let ri = recipe(p, qg, cs);
    let one = (pin.loose || (ri.is_some() && tab.pq[ri.unwrap()].3.len() >= ctx.minorder)) && !(pin.ordered && bq[0] >= 3 && e.solid < ctx.a);
    let two = !pin.ordered && pin.skip & 128 == 0 && !ctx.arms.is_empty() && pieces.len() <= ctx.maxdepth;
    if !one && !two { return; }
    ctx.pn[6] += 1;
    if prune_pin(ctx, pin, e.solid, &xb, pieces, false) != 0 { ctx.pn[7] += 1; return; }
    pieces.push((e.solid, xb));
    if one {
        let d = ldesc(&ctx.pstack, e.solid, e.face, e.k, e.order);
        let ax = ri.map(|r| (r, pieces[0].1.t, ctx.u, p, xb.t, wb, qg));
        close_pin(ctx, pin, pieces, ax, d);
    }
    if two {
        // Two arms: the pinned piece is a link in the middle of the chain the open search would
        // build from one end piece to the other. This arm and every stored arm through another
        // face of the pinned piece, within the same budgets: links (the pinned piece is one of
        // them) and links that are not through links.
        let arms = ctx.arms.clone();
        let sp = &ctx.lib[ctx.a];
        let (n1, u1) = (pieces.len() - 2, ctx.anytot - any_left);
        for a2 in arms.iter() {
            if a2.face == ctx.aface || n1 + a2.pieces.len() - 1 + 1 > ctx.maxdepth { continue; }
            let (fa, fb) = (ctx.aface, a2.face);
            let thru = dot(sp.fnorm[fa], sp.fnorm[fb]) < -1.0 + 1e-9 && (!pin.struts || (sp.faces[fa].len() == sp.faces[fb].len() && sp.v.len() == 2 * sp.faces[fa].len()));
            if u1 + a2.used + (!thru) as usize > ctx.anytot { continue; }
            // which end plays the seed of the open search: its axis order must be 3 or more
            let c12 = dot(wb, a2.wb);
            let e2 = &tab.ax[a2.n][a2.i];
            let x2 = a2.pieces[a2.pieces.len() - 1].1;
            let mut ax = None;
            if qg >= 3 { if let Some(r) = recipe(qg, a2.qg, c12) { if tab.pq[r].3.len() >= ctx.minorder { ax = Some((r, xb.t, wb, qg, x2.t, a2.wb, a2.qg)); } } }
            if ax.is_none() && a2.qg >= 3 { if let Some(r) = recipe(a2.qg, qg, c12) { if tab.pq[r].3.len() >= ctx.minorder { ax = Some((r, x2.t, a2.wb, a2.qg, xb.t, wb, qg)); } } }
            if ax.is_none() && !pin.loose { continue; }
            // the two arms must not overlap, themselves or under the group (inscribed spheres)
            let mut clash = false;
            'c: for &(s2, y) in &a2.pieces {
                for &(s1, x) in &pieces[1..] {
                    let r = ctx.lib[s1].inr + ctx.lib[s2].inr - 1e-4;
                    let d = sub(y.t, x.t);
                    let d2 = dot(d, d);
                    if d2 < r * r { clash = true; break 'c; }
                }
                if pin.hull.orbit_overlap(ctx.lib, y.t, ctx.lib[s2].inr, &pieces[1..]) { clash = true; break; }
            }
            if clash { continue; }
            ctx.pairs += 1;
            let mut reps = pieces.clone();
            reps.extend_from_slice(&a2.pieces);
            let mut d = ldesc(&ctx.pstack, e.solid, e.face, e.k, e.order);
            d.push(format!("and from f{} of the pinned piece", a2.face));
            d.extend(ldesc(&a2.stack, e2.solid, e2.face, e2.k, e2.order));
            close_pin(ctx, pin, &reps, ax, d);
        }
    }
    pieces.pop();
}

/// Pinned search, the end pieces on one open face: the axis lines of `ax[n]` that pass through
/// the centre (the origin of the hull frame), seen in the frame of the face.
fn test_pin(ctx: &mut Ctx, pin: &Pin, w: &Xf, n: usize, any_left: usize, pieces: &mut Vec<(usize, Xf)>) {
    // First the 31 axes of the group against the face alone: an end piece on this face can have
    // one of them as its axis only if the axis lies at a distance from the centre of the face, and
    // at an angle to its normal, that some axis line of `ax[n]` has. Nearly every face fails here.
    if pin.skip & 32 == 0 {
        let (c, nu) = (w.t, [w.r[0][2], w.r[1][2], w.r[2][2]]);
        let mut hit = false;
        for (a, _) in &pin.hull.axes {
            let x = cross(c, *a);
            let d2 = dot(x, x);
            if d2 > pin.dmax2[n] { continue; }
            if pin.keys[n].contains(&((d2.sqrt() * 1e5).round() as i64, (dot(nu, *a).abs() * 1e5).round() as i64)) { hit = true; break; }
        }
        ctx.tests += 31;
        ctx.st.tests += 31;
        if !hit { return; }
    }
    let o = w.inv().t;
    let lines = &pin.lines[n];
    ctx.tests += lines.len() as u64;
    ctx.st.tests += lines.len() as u64;
    ctx.st.calls += 1;
    if ctx.st.calls & 0xfff == 0 { ctx.st.flush(); }
    let tab = ctx.tab;
    for (l, x) in lines.iter().enumerate() {
        let d = [x[0] - o[0], x[1] - o[1], x[2] - o[2]];
        let c = [d[1] * x[5] - d[2] * x[4], d[2] * x[3] - d[0] * x[5], d[0] * x[4] - d[1] * x[3]];
        if c[0] * c[0] + c[1] * c[1] + c[2] * c[2] > 1e-12 { continue; }
        let ud = &tab.ud[n];
        for m in ud.lent[l] as usize..ud.lent[l + 1] as usize { entry_pin(ctx, pin, w, n, ud.ent[m] as usize, any_left, pieces); }
    }
}

/// Pinned search: `dfs` with the group known. Every link is tested against the hull and the 59
/// rotations as soon as it is placed; links that differ only in their exit face share the test.
fn dfs_pin(ctx: &mut Ctx, pin: &Pin, w: &Xf, n: usize, depth: usize, any_left: usize, pieces: &mut Vec<(usize, Xf)>) {
    ctx.pn[0] += 1;
    test_pin(ctx, pin, w, n, any_left, pieces);
    if depth >= ctx.maxdepth { return; }
    let tab = ctx.tab;
    let list = if any_left == 0 { &tab.thru[n] } else { &tab.links[n] };
    let mut last = (usize::MAX, 0, 0);
    let mut dead = true;
    let mut xl = Xf::ident();
    for l in list {
        if (l.solid, l.g, l.k) != last {
            last = (l.solid, l.g, l.k);
            xl = w.mul(&l.xp);
            let why = prune_pin(ctx, pin, l.solid, &xl, pieces, true);
            ctx.pn[1] += 1;
            ctx.pn[why] += (why != 0) as u64;
            dead = why != 0;
        }
        if dead { continue; }
        pieces.push((l.solid, xl));
        ctx.pstack.push((l.solid, l.g, l.k, l.h));
        dfs_pin(ctx, pin, &w.mul(&l.exit), l.hn, depth + 1, if l.through { any_left } else { any_left - 1 }, pieces);
        ctx.pstack.pop();
        pieces.pop();
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut solids_path = "solids.txt".to_string();
    let (mut depth, mut any) = (2usize, 1usize);
    let mut threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    let mut resume = false;
    let (mut maxrad, mut maxpieces) = (f64::MAX, usize::MAX);
    let mut maxfaces = usize::MAX;
    let (mut minorder, mut near) = (24usize, 0usize);
    let mut frames = false;
    let (mut decorate_file, mut decorate_id): (Option<String>, usize) = (None, 0);
    let mut beam_dec = 0usize;
    let mut third = 0usize;
    let mut outward = false;
    let mut list_seeds = false;
    let mut all_seeds = false;
    let mut range: Option<(usize, usize)> = None;
    let mut outdir = "out".to_string();
    let mut only: Option<Vec<String>> = None;
    let mut seeds_only: Option<Vec<String>> = None;
    let mut links_only: Option<Vec<String>> = None;
    let mut use_join = true;
    let mut use_suffix = true;
    let mut old_scan = false;
    let mut table_mem = 4.0f64;
    let mut use_share = true;
    let mut use_centre = true;
    let mut partials = false;
    let mut new_hulls: Option<String> = None;
    let mut partial_keys: Option<String> = None;
    let mut base_raqt = false;
    let (mut rounds, mut beam) = (1usize, 8usize);
    let mut combine_dir: Option<String> = None;
    let mut maxpairs = 2_000_000usize;
    let mut hull_file: Option<String> = None;
    let (mut pin_ordered, mut pin_loose, mut pin_cover, mut pin_poses) = (false, false, false, false);
    let mut pin_group = 60usize;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--solids" => { solids_path = args[i + 1].clone(); i += 1; }
            "--depth" => { depth = args[i + 1].parse().unwrap(); i += 1; }
            "--any" => { any = args[i + 1].parse().unwrap(); i += 1; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 1; }
            "--min-group" => { minorder = args[i + 1].parse().unwrap(); i += 1; }
            "--near" => { near = args[i + 1].parse().unwrap(); i += 1; }
            // record every (R)(A) toroid that passes the hull screens (all hull edges unit) even if
            // some hull edges are not edges of the toroid; the screens stay on
            "--frames" => { frames = true; near = usize::MAX; }
            "--seed-range" => { let v: Vec<usize> = args[i + 1].split(':').map(|x| x.parse().unwrap()).collect(); range = Some((v[0], v[1])); i += 1; }
            "--resume" => { resume = true; }
            "--no-join" => { use_join = false; }
            "--no-suffix-join" => { use_suffix = false; }
            "--old-scan" => { old_scan = true; }
            "--table-mem" => { table_mem = args[i + 1].parse().unwrap(); i += 1; }
            "--no-share" => { use_share = false; }
            "--no-centre-filter" => { use_centre = false; }
            "--partials" => { partials = true; }
            "--partial-keys" => { partial_keys = Some(args[i + 1].clone()); i += 1; }
            "--base-raqt" => { base_raqt = true; }
            "--rounds" => { rounds = args[i + 1].parse().unwrap(); i += 1; }
            "--beam" => { beam = args[i + 1].parse().unwrap(); i += 1; }
            "--new-hulls" => { new_hulls = Some(args[i + 1].clone()); i += 1; }
            "--combine" => { combine_dir = Some(args[i + 1].clone()); i += 1; }
            "--decorate" => { decorate_file = Some(args[i + 1].clone()); i += 1; }
            "--id" => { decorate_id = args[i + 1].parse().unwrap(); i += 1; }
            "--dec-beam" => { beam_dec = args[i + 1].parse().unwrap(); i += 1; }
            "--third" => { third = args[i + 1].parse().unwrap(); i += 1; }
            "--outward" => { outward = true; }
            "--list-seeds" => { list_seeds = true; }
            "--all-seeds" => { all_seeds = true; }
            "--max-pairs" => { maxpairs = args[i + 1].parse().unwrap(); i += 1; }
            "--max-radius" => { maxrad = args[i + 1].parse().unwrap(); i += 1; }
            "--max-faces" => { maxfaces = args[i + 1].parse().unwrap(); i += 1; }
            "--max-pieces" => { maxpieces = args[i + 1].parse().unwrap(); i += 1; }
            "--out" => { outdir = args[i + 1].clone(); i += 1; }
            // hull-first search: only toroids inside this convex hull (a vertex list in the frame of
            // the hull catalogue), from seeds placed where an on-axis piece can touch it
            "--hull" => { hull_file = Some(args[i + 1].clone()); i += 1; }
            "--pin-ordered" => { pin_ordered = true; }
            "--pin-loose" => { pin_loose = true; }
            "--pin-cover" => { pin_cover = true; }
            "--pin-poses" => { pin_poses = true; }
            "--pin-group" => { pin_group = args[i + 1].parse().unwrap(); assert!(pin_group == 60 || pin_group == 24, "--pin-group: 60 or 24"); i += 1; }
            "--links" => { links_only = Some(args[i + 1].split(',').map(|s| s.to_string()).collect()); i += 1; }
            "--only" => { only = Some(args[i + 1].split(',').map(|s| s.to_string()).collect()); i += 1; }
            "--seeds" => { seeds_only = Some(args[i + 1].split(',').map(|s| s.to_string()).collect()); i += 1; }
            x => panic!("unknown arg {}", x),
        }
        i += 1;
    }
    let lib = solids::load(&solids_path);
    if let Some(dir) = &combine_dir { let hulls: Option<HashSet<String>> = new_hulls.as_ref().map(|f| std::fs::read_to_string(f).unwrap().lines().map(|l| l.to_string()).collect());
        combine::combine(&lib, dir, maxpieces, threads, maxpairs, base_raqt, rounds, beam, hulls, third); return; }
    let active: Vec<bool> = lib.iter().map(|s| only.as_ref().map_or(true, |o| o.contains(&s.name)) && s.faces.len() <= maxfaces).collect();
    if let Some(f) = &decorate_file { let hulls: Option<HashSet<String>> = new_hulls.as_ref().map(|f| std::fs::read_to_string(f).unwrap().lines().map(|l| l.to_string()).collect());
        decorate::decorate(&lib, &active, f, decorate_id, depth, maxpieces, threads, hulls, &outdir, maxrad, beam_dec, outward); return; }
    // --links: which solids may be links. "struts" makes the free links prisms and antiprisms
    // (cube and octahedron included) passed base to base, i.e. the straight struts of a
    // node-and-strut frame. With --any K, up to K other pieces may sit in the chain as bends.
    let struts = links_only.as_ref().map_or(false, |l| l.len() == 1 && l[0] == "struts");
    let linkok: Vec<bool> = lib.iter().map(|s| match &links_only {
        None => true,
        Some(_) if struts => true,
        Some(l) => l.contains(&s.name),
    }).collect();
    // The suffix join needs compound tables with up to depth - any through links: a node with one
    // arbitrary link left is at least any - 1 links down the chain.
    let use_suffix = use_suffix && use_join && any >= 1 && hull_file.is_none();
    let atlev = if use_suffix && !list_seeds { depth.saturating_sub(any) } else { 0 };
    // The scan engine serves the joins below nodes that still have an arbitrary link to spend.
    let use_eng = use_join && !old_scan && any >= 1 && !list_seeds && hull_file.is_none();
    let tab = build_tables(&lib, &active, &linkok, struts, atlev, (table_mem.max(0.0) * 1e9) as usize, use_eng);
    let pin: Option<Pin> = hull_file.as_ref().map(|f| {
        let hull = pin::load(f, pin_group);
        let lines = tab.ud.iter().map(|u| { let mut v = Vec::new(); for d in 0..u.n { for l in u.lstart[d] as usize..u.lstart[d + 1] as usize { v.push([u.lp[l][0], u.lp[l][1], u.lp[l][2], u.w[0][d], u.w[1][d], u.w[2][d]]); } } v }).collect();
        let lines: Vec<Vec<[f64; 6]>> = lines;
        let mut keys = Vec::new();
        let mut dmax2 = Vec::new();
        for v in &lines {
            let mut ks: HashSet<(i64, i64), std::hash::BuildHasherDefault<validate::Fx>> = Default::default();
            let mut m: f64 = 0.0;
            for x in v {
                let c = cross([x[0], x[1], x[2]], [x[3], x[4], x[5]]);
                let d = norm(c);
                m = m.max(d);
                let (a, b) = ((d * 1e5).round() as i64, (x[5].abs() * 1e5).round() as i64);
                for da in -1..=1 { for db in -1..=1 { ks.insert((a + da, b + db)); } }
            }
            keys.push(ks);
            dmax2.push((m + 1e-4) * (m + 1e-4));
        }
        let phi = (1.0 + 5f64.sqrt()) / 2.0;
        let gens = if pin_group == 24 { [Xf::about([0.0; 3], [0.0, 0.0, 1.0], 0.5 * std::f64::consts::PI), Xf::about([0.0; 3], [1.0, 0.0, 0.0], 0.5 * std::f64::consts::PI)] }
            else { [Xf::about([0.0; 3], unit([0.0, 1.0, phi]), 0.4 * std::f64::consts::PI), Xf::about([0.0; 3], unit([1.0, 1.0, 1.0]), 2.0 * std::f64::consts::PI / 3.0)] };
        // PIN_SKIP: switch single tests off, to see what each one costs or loses (1 hull, 2 orbit, 4 exit-face reduction)
        Pin { hull, lines, keys, dmax2, ordered: pin_ordered, loose: pin_loose, cover: pin_cover, gens, skip: std::env::var("PIN_SKIP").ok().and_then(|x| x.parse().ok()).unwrap_or(0), struts }
    });
    // seeds: (solid, axis, face rep under the axis stabiliser)
    let mut seeds: Vec<(usize, usize, usize)> = Vec::new();
    for (si, s) in lib.iter().enumerate() {
        if !active[si] { continue; }
        if let Some(so) = &seeds_only { if !so.contains(&s.name) { continue; } }
        for (ai, &(u, ord)) in s.axes.iter().enumerate() {
            if !divisors(ord).iter().any(|d| *d >= 3) { continue; }
            let stab: Vec<usize> = (0..s.syms.len()).filter(|&k| dot(mv(&s.syms[k], u), u).abs() > 1.0 - 1e-9).collect();
            for f in 0..s.faces.len() {
                if stab.iter().all(|&k| s.fperm[k][f] >= f) { seeds.push((si, ai, f)); }
            }
        }
    }
    // per seed, the first seed of the list that a rotation of the seed solid carries it onto
    let first = canon::first_of_class(&lib, &seeds);
    if list_seeds {
        // the seed list as --seed-range counts it: index, solid, order of the axis, exit face, its size,
        // and the first seed of its class of congruent seeds (itself, unless the seed is a copy)
        for (i, &(si, ai, f)) in seeds.iter().enumerate() { println!("{}\t{}\t{}\t{}\t{}\t{}", i, lib[si].name, lib[si].axes[ai].1, f, lib[si].faces[f].len(), first[i]); }
        return;
    }
    let lo = range.map_or(0, |r| r.0.min(seeds.len()));
    if let Some((a, b)) = range { seeds = seeds[a.min(seeds.len())..b.min(seeds.len())].to_vec(); }
    // Output directory and checkpoint. checkpoint.txt holds the run's settings, every result's
    // dedupe signature and every completed seed, so --resume can skip finished seeds and append.
    std::fs::create_dir_all(format!("{}/off", outdir)).unwrap();
    // SAMPLE_L1=K,R (see G_SAMPLE). It goes into the settings line, so a sampled directory cannot
    // be resumed as a full run; without it the line is what it always was.
    let sample: Vec<usize> = std::env::var("SAMPLE_L1").ok().map_or(vec![1, 0], |v| v.split(',').map(|x| x.parse().unwrap()).collect());
    assert!(sample.len() == 2 && sample[1] < sample[0], "SAMPLE_L1=K,R needs 0 <= R < K");
    G_SAMPLE[0].store(sample[0], Ordering::Relaxed);
    G_SAMPLE[1].store(sample[1], Ordering::Relaxed);
    let config = format!("config depth={} any={} min-group={} near={} only={} seeds={} range={:?} nseeds={}", depth, any, minorder, near,
        only.as_ref().map_or("all".to_string(), |v| v.join(",")), seeds_only.as_ref().map_or("all".to_string(), |v| v.join(",")), range, seeds.len())
        + &(if maxrad < f64::MAX { format!(" max-radius={}", maxrad) } else { String::new() })
        + &links_only.as_ref().map_or(String::new(), |l| format!(" links={}", l.join(",")))
        + &(if maxfaces < usize::MAX { format!(" max-faces={}", maxfaces) } else { String::new() })
        + &(if maxpieces < usize::MAX { format!(" max-pieces={}", maxpieces) } else { String::new() })
        + &(if sample[0] > 1 { format!(" sample-l1={},{}", sample[0], sample[1]) } else { String::new() })
        + &hull_file.as_ref().map_or(String::new(), |f| format!(" hull={}{}{}{}{}", f, if pin_ordered { " pin-ordered" } else { "" }, if pin_loose { " pin-loose" } else { "" }, if pin_cover { " pin-cover" } else { "" }, if pin_group != 60 { " pin-group=24" } else { "" }));
    // Congruent seeds: `copy[i]` is the seed of this run that stands in for seed i, if any. That is
    // the first seed of its class, and only when it is itself part of this run, so a run of any
    // range finds what it found before. Off where the search is not the same for every copy: a
    // sample takes links by their place in the list, and --partials files placements under the
    // seed's axis number.
    let cut = !all_seeds && !partials && sample[0] == 1 && hull_file.is_none();
    let copy: Vec<Option<usize>> = (0..seeds.len()).map(|i| { let f = first[lo + i]; if cut && f != lo + i && f >= lo { Some(f - lo) } else { None } }).collect();
    let ckpath = format!("{}/checkpoint.txt", outdir);
    let mut done = vec![false; seeds.len()];
    // seeds an earlier session marked finished without searching them
    let mut marked = 0usize;
    let mut seen: HashSet<String> = HashSet::new();
    let mut nres = 0usize;
    let resuming = resume && std::path::Path::new(&ckpath).exists();
    if resuming {
        let txt = std::fs::read_to_string(&ckpath).unwrap();
        let mut lines = txt.lines();
        let old = lines.next().unwrap_or("");
        if old != config {
            eprintln!("--resume: {} was made with different settings\n  there: {}\n  now:   {}", outdir, old, config);
            std::process::exit(2);
        }
        for l in lines {
            if let Some(x) = l.strip_prefix("seed ") { if let Ok(i) = x.parse::<usize>() { if i < done.len() { done[i] = true; } } }
            else if let Some(x) = l.strip_prefix("sig ") {
                if let Some((id, sig)) = x.split_once('\t') { if let Ok(id) = id.parse::<usize>() { nres = nres.max(id + 1); seen.insert(sig.to_string()); } }
            }
            else if l.starts_with("congruent ") { marked += 1; }
        }
        if !cut && marked > 0 {
            eprintln!("--resume: {} seeds of {} are marked finished as copies of other seeds and were not searched; this run would search every seed\n  (--all-seeds, --partials or SAMPLE_L1). Resume without that, or use a new --out directory.", marked, outdir);
            std::process::exit(2);
        }
    }
    // the copies still open: finished here and now, without a search
    let skip: Vec<usize> = (0..seeds.len()).filter(|&i| !done[i] && copy[i].is_some()).collect();
    let nold = done.iter().filter(|d| **d).count();
    let open = |name: &str| std::fs::OpenOptions::new().create(true).write(true).append(resuming).truncate(!resuming).open(format!("{}/{}", outdir, name)).unwrap();
    let mut tsv = open("results.tsv");
    let jsonl = open("results.jsonl");
    let mut ckpt = open("checkpoint.txt");
    *LOG.lock().unwrap() = Some(open("run.log"));
    if !resuming {
        writeln!(tsv, "id\tclass\tgroup\tgenus\tpieces\tA_viol\tQ_missing\tQ_edges\thull\trin\trcirc\troundness\thull_faces\tV\tE\tF\tcontent\tchain").unwrap();
        writeln!(ckpt, "{}", config).unwrap();
    }
    // A copy is recorded the way any finished seed is, with a line before it that says why and
    // names its stand-in (both numbered as the "seed" lines are). One write per seed: a kill
    // cannot leave the mark without the seed line.
    for &i in &skip { ckpt.write_all(format!("congruent {} {}\nseed {}\n", i, copy[i].unwrap(), i).as_bytes()).unwrap(); done[i] = true; }
    let todo: Vec<usize> = (0..seeds.len()).filter(|i| !done[*i]).collect();
    let nfin = AtomicUsize::new(seeds.len() - todo.len());
    let hulls: Option<HashSet<String>> = new_hulls.as_ref().map(|f| std::fs::read_to_string(f).unwrap_or_else(|e| panic!("--new-hulls {}: {}", f, e)).lines().map(|l| l.to_string()).collect());
    let pkeys: Option<HashSet<[i64; 5]>> = partial_keys.as_ref().map(|f| std::fs::read_to_string(f).unwrap().lines().filter_map(|l| { let v: Vec<i64> = l.split_whitespace().filter_map(|x| x.parse().ok()).collect(); if v.len() == 5 { Some([v[0], v[1], v[2], v[3], v[4]]) } else { None } }).collect());
    let part = if partials { Some(std::fs::OpenOptions::new().create(true).append(true).open(format!("{}/partials.tsv", outdir)).unwrap()) } else { None };
    let shared = Mutex::new(Shared { seen, hulls, tsv, jsonl, ckpt, part, pkeys, n: nres, reasons: Default::default() });
    say(format!("{}{}", if resuming { "resuming: " } else { "" }, config));
    if !skip.is_empty() {
        say(format!("congruent seeds: {} are rotated copies of an earlier seed of this run and count as finished unsearched (--all-seeds searches them too)", skip.len()));
        shared.lock().unwrap().reasons.insert("seed-congruent", skip.len() as u64);
    }
    say(format!("through links {:?}", tab.thru.iter().map(|v| v.len()).collect::<Vec<_>>()));
    if let Some(p) = &pin {
        let mut fs: Vec<(usize, usize)> = Vec::new();
        for n in &p.hull.nface { match fs.iter_mut().find(|x| x.0 == *n) { Some(x) => x.1 += 1, None => fs.push((*n, 1)) } }
        say(format!("pinned: hull R {:.6} rin {:.6} vertices {} in {} orbits, faces {} (corners x count {:?}), axis lines per polygon {:?}", p.hull.rc, p.hull.rin, p.hull.v.len(), p.hull.orb.len(), p.hull.planes.len(), fs, p.lines.iter().map(|v| v.len()).collect::<Vec<_>>()));
    }
    if use_join { say(format!("join: directions {:?} rotation classes {:?} (through {:?}) merged directions {:?} (through {:?})", tab.ud.iter().map(|v| v.n).collect::<Vec<_>>(),
        tab.rc[1].iter().map(|v| v.len()).collect::<Vec<_>>(), tab.rc[0].iter().map(|v| v.len()).collect::<Vec<_>>(),
        tab.pt[1].iter().map(|v| v.n).collect::<Vec<_>>(), tab.pt[0].iter().map(|v| v.n).collect::<Vec<_>>())); }
    for l in &tab.atlog { say(l.clone()); }
    say(format!("solids {} seeds {} ({} already done) threads {} axtab {:?} links {:?}", lib.len(), seeds.len(), seeds.len() - todo.len(), threads,
        tab.ax.iter().map(|v| v.len()).collect::<Vec<_>>(), tab.links.iter().map(|v| v.len()).collect::<Vec<_>>()));
    // The centre filter (centre.rs), for jobs that use icosahedral recipes. Switches for checking
    // and measuring it: CENTRE_CHECK=N, CENTRE_KEEPCACHE=1, CENTRE_NOLOG=1, CENTRE_NOEXACT=1, CENTRE_TIME=K,
    // CENTRE_LOGCAP=N (notes per chain node, 64 bytes each; default 1 << 20).
    let cenv = |k: &str| std::env::var(k).ok().map_or(0u64, |v| v.parse().unwrap_or_else(|_| panic!("{}={}: not a whole number", k, v)));
    let (ccheck, ctime, cmode, cexact) = (cenv("CENTRE_CHECK"), cenv("CENTRE_TIME") as u32, if cenv("CENTRE_KEEPCACHE") > 0 { 1u8 } else if cenv("CENTRE_NOLOG") > 0 { 2 } else { 0 }, cenv("CENTRE_NOEXACT") == 0);
    let ccap = if std::env::var("CENTRE_LOGCAP").is_ok() { cenv("CENTRE_LOGCAP") as usize } else { 1 << 20 };
    let ctab = if use_centre && hull_file.is_none() && minorder <= 60 && tab.pq.iter().any(|x| x.3.len() == 60) { let t = std::time::Instant::now(); let c = centre::Tabs::build(&tab.pq);
        say(format!("centre filter on (icosahedral recipes), tables in {:.2}s{}{}", t.elapsed().as_secs_f64(), if ccheck > 0 { " [check: nothing is dropped]" } else if ctime > 0 { " [time: nothing is dropped]" } else if cmode == 1 { " [keep-cache]" } else if cmode == 2 { " [no log]" } else { "" }, if cexact { "" } else { " [no exact tests]" }));
        if ccheck > 0 {
            let (lines, ok) = c.selftest(&tab.pq);
            say("centre self-test:".to_string());
            for l in lines { say(l); }
            assert!(ok, "centre filter: a table failed its self-test");
        }
        Some(c) } else { None };
    let cacc = Mutex::new((centre::Chk::default(), [0u64; 6]));
    let next = AtomicUsize::new(0);
    let (tests, hits) = (AtomicU64::new(0), AtomicU64::new(0));
    // REV_AXIS=1 hands the search every seed axis the other way round. A check: the axis list
    // stores one of the two directions of a line, and neither the hits nor the results may
    // depend on which (the seed list and the congruent-seed cut rely on it).
    let rev_axis = std::env::var("REV_AXIS").is_ok();
    let t0 = std::time::Instant::now();
    std::thread::scope(|sc| {
        if std::env::var("WATCH").is_ok() {
            sc.spawn(|| while G_DONE.load(Ordering::Relaxed) == 0 {
                // sleep in short steps so the process exits promptly when the work is done
                for _ in 0..40 { if G_DONE.load(Ordering::Relaxed) != 0 { return; } std::thread::sleep(std::time::Duration::from_millis(250)); }
                say(format!("watch {:.0}s seeds {}/{} tests {} hits {} quick {} validate_cpu_s {:.1} join_scan_cpu_s {:.1} join_apply_cpu_s {:.1}", t0.elapsed().as_secs_f64(), nfin.load(Ordering::Relaxed), seeds.len(), G_TESTS.load(Ordering::Relaxed),
                    G_HITS.load(Ordering::Relaxed), G_QUICK.load(Ordering::Relaxed), G_VAL_NS.load(Ordering::Relaxed) as f64 / 1e9, G_SCAN_NS.load(Ordering::Relaxed) as f64 / 1e9, G_APPLY_NS.load(Ordering::Relaxed) as f64 / 1e9));
                let parts: Vec<String> = (0..12).filter(|k| G_R[*k].load(Ordering::Relaxed) > 0).map(|k| format!("{} n={} cpu={:.1}s", RNAMES[k], G_R[k].load(Ordering::Relaxed), G_RNS[k].load(Ordering::Relaxed) as f64 / 1e9)).collect();
                say(format!("  {}", parts.join(" | ")));
            });
        }
        let workers: Vec<_> = (0..threads).map(|_| {
            sc.spawn(|| loop {
                let k = next.fetch_add(1, Ordering::Relaxed);
                if k >= todo.len() { break; }
                let i = todo[k];
                let (si, ai, f) = seeds[i];
                let s = &lib[si];
                let u = if rev_axis { scale(s.axes[ai].0, -1.0) } else { s.axes[ai].0 };
                let mut inside = (f64::MIN, f64::MAX);
                for f in 0..s.faces.len() {
                    let (a, b) = (dot(s.fnorm[f], u), dot(s.fnorm[f], s.v[s.faces[f][0]]) - 1e-6);
                    if a > 0.0 { inside.1 = inside.1.min(b / a); } else if a < 0.0 { inside.0 = inside.0.max(b / a); }
                }
                let mut ctx = Ctx { lib: &lib, ai, screen: (near == 0 || frames) && !partials, partials, tab: &tab, a: si, u, maxdepth: depth, ordered: seeds_only.is_none(), minorder, near, shared: &shared, outdir: &outdir, tests: 0, hits: 0,
                    cf: centre::State::new(ctab.as_ref(), ccheck, ctime, cmode, cexact, ccap),
                    desc: vec![format!("{}[ax{} f{}]", s.name, s.axes[ai].1, f)], reasons: Default::default(), scratch: Default::default(),
                    pdiv: divisors(s.axes[ai].1).into_iter().filter(|x| *x >= 3).collect(), inside, st: Default::default(),
                    axrot: Vec::new(), maxrad, pruned: 0, join: use_join, sbin: Box::new([false; 65536]), ssym: Box::new([false; 65536]), sdil: Vec::new(), share: use_share, check: std::env::var("SHARE_CHECK").is_ok(), gc: Default::default(), gce: Vec::new(), gcg: Vec::new(), gcent: Vec::new(), gcstab: Vec::new(), gc_np: 1, ex: [0.0; 3], ey: [0.0; 3], pre_ov: 0, pre_q: 0, pend: Vec::new(), bins: Vec::new(), scos: Vec::new(), sqm: Vec::new(), srex: Vec::new(), seed_ov: 0, cand: Vec::new(), suffix: use_suffix, pool: Vec::new(), watch: std::env::var("WATCH").is_ok(), eng: scan::Eng::new(use_eng), ord: Vec::new(), held: Vec::new(), pp: 0, pn: [0; 12], pstack: Vec::new(), arms: Default::default(), newarms: Vec::new(), collect: false, aface: 0, anytot: any, pairs: 0 };
                for x in &tab.pq {
                    if !ctx.pdiv.contains(&x.0) || x.3.len() < minorder { continue; }
                    let b = ((x.2 + 1.0) * 4096.0) as usize;
                    for k in b.saturating_sub(1)..=b + 1 { ctx.sbin[k] = true; }
                    let k = match ctx.scos.iter().position(|c| (c - x.2).abs() < 1e-9) { Some(k) => k, None => { ctx.scos.push(x.2); ctx.sqm.push(0); ctx.srex.push(f64::MAX); ctx.scos.len() - 1 } };
                    ctx.sqm[k] |= 1 << x.1;
                    ctx.srex[k] = ctx.srex[k].min(seed_rex(s.inr, x.0, x.3.len()));
                }
                for b in 0..=8192usize { ctx.ssym[b] = ctx.sbin[b] || ctx.sbin[8192 - b] || (b < 8192 && ctx.sbin[8191 - b]) || ctx.sbin[8193 - b.min(8193)]; }
                ctx.eng.seed(&tab, &ctx.scos, &ctx.sqm, ctx.ordered, ctx.a);
                for d in DIL {
                    let mut pre = vec![0u32; 8195];
                    for b in 0..=8193usize { pre[b + 1] = pre[b] + ctx.ssym[b] as u32; }
                    let mut bm = Box::new([false; 65536]);
                    for b in 0..=8193usize { bm[b] = pre[(b + d + 1).min(8194)] > pre[b.saturating_sub(d)]; }
                    ctx.sdil.push(bm);
                }
                let a = if u[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                ctx.ex = unit(cross(u, a));
                ctx.ey = cross(u, ctx.ex);
                ctx.axrot = ctx.pdiv.iter().map(|&p| rot_sc(u, tab.sc[p])).collect();
                ctx.scratch.max_pieces = maxpieces;
                let mut pieces = vec![(ctx.a, Xf::ident())];
                let w = s.frames[f][0];
                // if even the closest allowed centre is beyond the radius limit, every hit of this seed
                // would be a seed-overlap or out of range: nothing to search
                if let Some(pin) = &pin {
                    // The seed in every pose in which it touches the hull. Exit faces: all that the
                    // seed's own symmetries about its axis make of `f` (the open search covers them
                    // through the free roll), up to the rotations of the group that keep the placed seed.
                    let ord = s.axes[ai].1;
                    // the order of the group axis the seed's axis can lie on
                    let p = if pin.hull.grp.len() == 24 { if ord % 4 == 0 { 4 } else if ord % 3 == 0 { 3 } else { 0 } } else if ord % 5 == 0 { 5 } else if ord % 3 == 0 { 3 } else { 0 };
                    let stab: Vec<usize> = (0..s.syms.len()).filter(|&k| dot(mv(&s.syms[k], u), u).abs() > 1.0 - 1e-9).collect();
                    let mut forbit: Vec<usize> = stab.iter().map(|&k| s.fperm[k][f]).collect();
                    forbit.sort();
                    forbit.dedup();
                    let (h0, n0, c0) = (ctx.hits, ctx.pn[0], ctx.pn[6]);
                    // an axis that a symmetry of the solid carries to an earlier axis gives the same placed
                    // solids and the same chains (the exit faces follow the symmetry): searched there
                    let first = !(0..ai).any(|aj| s.syms.iter().any(|m| dot(mv(m, u), s.axes[aj].0).abs() > 1.0 - 1e-9));
                    let poses = if p > 0 && (first || pin.skip & 64 != 0) { pin.hull.poses(&lib, si, u, p) } else { Vec::new() };
                    let mut plist: Vec<String> = Vec::new();
                    for (xi, x) in poses.iter().enumerate() {
                        if norm(x.t) > maxrad || prune_pin(&ctx, pin, si, x, &[], false) != 0 { ctx.pn[11] += 1; continue; }
                        ctx.pn[8] += 1;
                        plist.push(format!("{:.4}", dot(x.t, mv(&x.r, u))));
                        if pin_poses { continue; }
                        let keep: Vec<usize> = stab.iter().cloned().filter(|&k| { let g = mmul(&x.r, &mmul(&s.syms[k], &mt(&x.r))); dist(mv(&g, x.t), x.t) < 1e-6 && pin.hull.grp.iter().any(|h| mclose(&h.r, &g, 1e-6)) }).collect();
                        ctx.u = mv(&x.r, u);
                        ctx.pp = p;
                        if !pin.ordered && pin.skip & 128 == 0 && depth >= 1 {
                            // two arms: first every closed arm of at most depth - 1 links, through every face
                            let key = (si, ai, xi);
                            let have = { let c = ARMS.lock().unwrap(); match &*c { Some((k, a)) if *k == key => Some(a.clone()), _ => None } };
                            ctx.arms = match have { Some(a) => a, None => {
                                ctx.collect = true;
                                ctx.maxdepth = depth - 1;
                                let saved = ctx.pn;
                                for f3 in 0..s.faces.len() {
                                    ctx.aface = f3;
                                    let mut pieces = vec![(ctx.a, *x)];
                                    dfs_pin(&mut ctx, pin, &x.mul(&s.frames[f3][0]), s.faces[f3].len(), 0, any, &mut pieces);
                                }
                                ctx.pn = saved;
                                ctx.collect = false;
                                ctx.maxdepth = depth;
                                let a = std::sync::Arc::new(std::mem::take(&mut ctx.newarms));
                                *ARMS.lock().unwrap() = Some((key, a.clone()));
                                a
                            } };
                        }
                        for &f2 in &forbit {
                            if pin.skip & 4 == 0 && !keep.iter().all(|&k| s.fperm[k][f2] >= f2) { continue; }
                            ctx.pn[9] += 1;
                            ctx.aface = f2;
                            ctx.desc = vec![format!("{}[ax{} f{}] pinned at {:.4}", s.name, ord, f2, dot(x.t, ctx.u))];
                            let mut pieces = vec![(ctx.a, *x)];
                            let w = x.mul(&s.frames[f2][0]);
                            dfs_pin(&mut ctx, pin, &w, s.faces[f2].len(), 0, any, &mut pieces);
                        }
                    }
                    if !poses.is_empty() { say(format!("pin seed {} {} ax{} f{}: poses {} (dead {}) at [{}] nodes {} closed {} hits {} pairs {} arms {}", i + range.map_or(0, |r| r.0), s.name, ord, f, plist.len(), poses.len() - plist.len(), plist.join(" "), ctx.pn[0] - n0, ctx.pn[6] - c0, ctx.hits - h0, ctx.pairs, ctx.arms.len())); }
                    if ctx.pairs > 0 { *ctx.reasons.entry("pin-pairs").or_insert(0) += ctx.pairs; }
                    for k in 0..12 { if ctx.pn[k] > 0 { *ctx.reasons.entry(PNAMES[k]).or_insert(0) += ctx.pn[k]; } }
                } else
                if ctx.srex.iter().all(|r| r - 2e-6 > maxrad) { ctx.reasons.insert("seed-dead", 1); }
                else if ctx.suffix && any == 1 { let mi = ctx.eng.root(); visit(&mut ctx, &w, s.faces[f].len(), depth, &mut pieces, mi); }
                else { dfs(&mut ctx, &w, s.faces[f].len(), 0, any, &mut pieces); }
                publish_held(&mut ctx);
                ctx.st.flush();
                ctx.eng.flush();
                if ctx.seed_ov > 0 { *ctx.reasons.entry("seed-overlap").or_insert(0) += ctx.seed_ov; }
                if ctx.pre_ov > 0 { *ctx.reasons.entry("prefix-overlap").or_insert(0) += ctx.pre_ov; }
                if ctx.cf.dropped > 0 { *ctx.reasons.entry("centre-overlap").or_insert(0) += ctx.cf.dropped; }
                if ctx.cf.tabs.is_some() { let mut c = cacc.lock().unwrap(); c.0.merge(&ctx.cf.chk); for k in 0..5 { c.1[k] += ctx.cf.stat[k]; } c.1[5] = c.1[5].max(ctx.cf.stat[5]).max(ctx.cf.lkk.len() as u64); }
                if ctx.pre_q > 0 { *ctx.reasons.entry("prefix-q").or_insert(0) += ctx.pre_q; }
                if ctx.pruned > 0 { *ctx.reasons.entry("pruned-subtrees").or_insert(0) += ctx.pruned; }
                if ctx.st.quick_total > 0 { *ctx.reasons.entry("overlap-quick").or_insert(0) += ctx.st.quick_total; }
                tests.fetch_add(ctx.tests, Ordering::Relaxed);
                {
                    let mut sh = shared.lock().unwrap();
                    for (k, v) in &ctx.reasons { *sh.reasons.entry(*k).or_insert(0) += *v; }
                    // the seed's results are already on disk, so it is safe to mark it complete
                    writeln!(sh.ckpt, "seed {}", i).unwrap();
                }
                hits.fetch_add(ctx.hits, Ordering::Relaxed);
                let nf = nfin.fetch_add(1, Ordering::Relaxed) + 1;
                if nf % 10 == 0 || nf == seeds.len() { say(format!("seeds done {}/{} {:.0}s", nf, seeds.len(), t0.elapsed().as_secs_f64())); }
            })
        }).collect();
        for w in workers { w.join().unwrap(); }
        G_DONE.store(1, Ordering::Relaxed);
    });
    let sh = shared.lock().unwrap();
    if ctab.is_some() {
        let c = cacc.lock().unwrap();
        if ccheck > 0 {
            let (lines, tsv) = centre::report(&c.0, ccheck);
            for l in lines { say(l); }
            std::fs::write(format!("{}/centre-check.tsv", outdir), tsv.join("\n") + "\n").unwrap();
        }
        else if std::env::var("WATCH").is_ok() { say(format!("centre filter: {} icosahedral (candidate, p, q), dropped {}, noted {}, cache entries filled from a note {} ({} searches, {} notes looked at; at most {} notes at one chain node)", c.1[0], sh.reasons.get("centre-overlap").copied().unwrap_or(0), c.1[1], c.1[4], c.1[2], c.1[3], c.1[5])); }
    }
    say(format!("done {:.1}s tests {} hits {} unique {} reasons {:?}{}", t0.elapsed().as_secs_f64(), tests.load(Ordering::Relaxed), hits.load(Ordering::Relaxed), sh.n, sh.reasons,
        if nold > 0 { " (counts cover this session only; unique is the total)" } else { "" }));
    for l in scan::report() { say(l); }
}
