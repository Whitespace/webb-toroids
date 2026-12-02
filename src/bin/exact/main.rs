//! Exact node-and-strut search. See the README section "Exact search".
//!
//! Everything lives in one fixed icosahedral frame. A joint is a regular polygon whose edges all
//! run along the 61-line star; a chain goes from joint to joint, and what a solid does on a joint
//! (where its other joints are, which of its axes are axes of the frame) is computed once, in
//! exact arithmetic, and looked up afterwards. Positions are exact vectors over K, so "the chain
//! ends on an axis that meets the seed's axis" is an exact linear equation, answered by a hash
//! lookup. The geometric checks on a closed chain are those of the open search (`validate`).
#![allow(dead_code)]
#[path = "../../geom.rs"]
mod geom;
#[path = "../../simd.rs"]
mod simd;
#[path = "../../solids.rs"]
mod solids;
#[path = "../../validate.rs"]
mod validate;
mod field;
mod frame;
mod model;
mod place;
mod zk;

use field::*;
use frame::Frame;
use geom::*;
use model::Model;
use place::{place, Placed};
use solids::Solid;
use zk::*;
use std::hash::BuildHasherDefault;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

struct Cfg {
    depth: usize,
    any: usize,
    struts: bool,
    maxrad: f64,
    maxpieces: usize,
    active: Vec<bool>,
    linkok: Vec<bool>,
}

type FxMap<K2, V> = HashMap<K2, V, BuildHasherDefault<validate::Fx>>;

/// an exact number as a hash-map key (hashed in one step)
#[derive(PartialEq, Eq, Clone, Copy)]
struct ZKey(ZK);
impl std::hash::Hash for ZKey { fn hash<H: std::hash::Hasher>(&self, h: &mut H) { h.write_u64(zhash(0, &self.0)); } }

/// One way to end a chain on a joint: entry `ei` of the joint's table on its axis `xi`, which is
/// frame line `ln`. `key` is the offset of that axis along the normal of the plane it must share
/// with the seed's axis; `ap` is the entry's share of alpha. Both exact, as integers.
struct JEnt { ei: u32, xi: u8, ln: u8, key: ZK, ap: ZK }

/// The end lines that occur on a joint, each with the values its keys take, sorted, in floating
/// point: a first look that costs three multiplications before the exact one.
type JLines = Vec<(usize, Vec<f64>)>;

/// What can sit on one joint: every active solid, every flag.
struct PortTab {
    ents: Vec<Placed>,
    /// per seed line (slot): hash of (end line, key) -> the entries, sorted by (line, key, ap) so
    /// that entries with the same centre are neighbours
    join: Vec<FxMap<u64, Vec<JEnt>>>,
    /// per seed line (slot): the end lines that occur at all
    jlines: Vec<JLines>,
}

/// Per pair of lines (a, b), as integer forms on positions: the normal m = u_a x u_b (times
/// `lm`), and fa (times `lf`) with alpha = fa . D where D = beta u_b - alpha u_a.
struct Pair { m: Q3, fa: Q3, mf: V3 }

struct World<'a> {
    lib: &'a [Solid],
    models: &'a [Option<Model>],
    fr: &'a Frame,
    cfg: &'a Cfg,
    tabs: Vec<OnceLock<PortTab>>,
    pairs: Vec<Vec<Option<Pair>>>,
    lf: i64,
    seed_lines: Vec<usize>,
}

struct Seed { pl: Placed, line: usize, q: V3K, port: u32 }

struct Out {
    seen: HashSet<String>,
    tsv: std::fs::File,
    jsonl: std::fs::File,
    log: std::fs::File,
    n: usize,
    reasons: BTreeMap<&'static str, u64>,
    hulls: BTreeMap<String, usize>,
    dir: String,
}

impl<'a> World<'a> {
    fn tab(&self, p: u32) -> &PortTab {
        self.tabs[p as usize].get_or_init(|| {
            let k = self.fr.ports[p as usize].k;
            let mut ents = Vec::new();
            for (si, s) in self.lib.iter().enumerate() {
                if !self.cfg.active[si] { continue; }
                for &(f, m) in &s.flags {
                    if s.faces[f].len() == k { ents.push(place(self.fr, self.lib, self.models, p, si, f, m, true, false)); }
                }
            }
            let mut join = Vec::new();
            let mut jlines = Vec::new();
            for &a in &self.seed_lines {
                let mut map: FxMap<u64, Vec<JEnt>> = HashMap::default();
                let mut used: Vec<Vec<f64>> = vec![Vec::new(); 31];
                for (ei, e) in ents.iter().enumerate() {
                    for (xi, (ln, pt)) in e.axes.iter().enumerate() {
                        if let Some(pr) = &self.pairs[a][*ln] {
                            used[*ln].push(dot(vf(pt), pr.mf));
                            let ptz = zv(pt);
                            let key = zdot(&ptz, &pr.m);
                            map.entry(zhash(*ln as u64, &key)).or_default().push(JEnt { ei: ei as u32, xi: xi as u8, ln: *ln as u8, key, ap: zdot(&ptz, &pr.fa) });
                        }
                    }
                }
                for v in map.values_mut() { v.sort_by(|x, y| (x.ln, &x.key, &x.ap, x.ei, x.xi).cmp(&(y.ln, &y.key, &y.ap, y.ei, y.xi))); }
                join.push(map);
                let mut jl: JLines = Vec::new();
                for (ln, mut v) in used.into_iter().enumerate() {
                    if v.is_empty() { continue; }
                    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
                    v.dedup_by(|x, y| (*x - *y).abs() < 1e-9);
                    jl.push((ln, v));
                }
                jlines.push(jl);
            }
            PortTab { ents, join, jlines }
        })
    }
}

struct Ctx<'a> {
    w: &'a World<'a>,
    sc: validate::Scratch,
    reasons: BTreeMap<&'static str, u64>,
    /// the seed: its line, the slot of that line, its description
    a: usize,
    slot: usize,
    seed_desc: String,
    uf: V3,
    /// direction of the seed line, not normalised, and 1 / (L lf): centre = -alpha * ua
    ua: V3,
    ascale: f64,
    /// the chain so far: placements for `validate`, and the table entries and exits taken
    pieces: Vec<(usize, Xf)>,
    path: Vec<(&'a Placed, usize)>,
    nodes: u64,
    hits: u64,
    found: u64,
    out: &'a Mutex<Out>,
    /// the seed's centres met so far: exact alpha -> index into `cen`
    gid: FxMap<ZKey, u32>,
    cen: Vec<V3>,
    /// stat[i]: for chain piece i, centre index -> (stamp, does the chain up to and including
    /// piece i already fail the inscribed-sphere tests under that centre). An entry counts only
    /// while its stamp is `stamp[i]`, which changes whenever piece i does.
    stat: Vec<FxMap<u32, (u64, bool)>>,
    stamp: Vec<u64>,
    clock: u64,
    ordered: bool,
    /// measuring aid (EXACT_SKIP): 1 = count closed chains without testing them, 2 = walk the chains only
    skip: u8,
}

/// The cheap rejections of `validate` for one piece under one centre, against itself and the
/// pieces before it: the centre strictly inside the piece, or its inscribed sphere overlapping
/// that of an image of itself or of an earlier piece. Same tests, same tolerances.
fn piece_dead(lib: &[Solid], gf: &[M3], centre: V3, pieces: &[(usize, Xf)], i: usize) -> bool {
    let (s, x) = pieces[i];
    let sl = &lib[s];
    let o = mv(&mt(&x.r), sub(centre, x.t));
    if norm(o) > 1e-6 && (0..sl.faces.len()).all(|f| dot(sl.fnorm[f], sub(o, sl.v[sl.faces[f][0]])) < -1e-6) { return true; }
    let rel = sub(x.t, centre);
    for g in &gf[1..] {
        let c = add(centre, mv(g, rel));
        for &(s2, x2) in &pieces[..=i] {
            let d = sub(x2.t, c);
            let d2 = dot(d, d);
            let r = lib[s2].inr + sl.inr - 1e-4;
            if d2 > 1e-10 && d2 < r * r { return true; }
        }
    }
    false
}

impl<'a> Ctx<'a> {
    fn prefix_dead(&mut self, gi: u32) -> bool {
        let centre = self.cen[gi as usize];
        for i in 0..self.pieces.len() {
            let dead = match self.stat[i].get(&gi) {
                Some(&(st, d)) if st == self.stamp[i] => d,
                _ => { let d = piece_dead(self.w.lib, &self.w.fr.gf, centre, &self.pieces, i); self.stat[i].insert(gi, (self.stamp[i], d)); d }
            };
            if dead { return true; }
        }
        false
    }
    fn push(&mut self, piece: (usize, Xf)) {
        self.pieces.push(piece);
        let lv = self.pieces.len() - 1;
        if self.stat.len() <= lv { self.stat.resize_with(lv + 1, HashMap::default); self.stamp.resize(lv + 1, 0); }
        self.clock += 1;
        self.stamp[lv] = self.clock;
    }
    fn count(&mut self, why: &'static str, n: u64) { *self.reasons.entry(why).or_insert(0) += n; }
}

fn xf_json(x: &Xf) -> String {
    format!("[{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e}]",
        x.r[0][0], x.r[0][1], x.r[0][2], x.r[1][0], x.r[1][1], x.r[1][2], x.r[2][0], x.r[2][1], x.r[2][2], x.t[0], x.t[1], x.t[2])
}

fn write_off(path: &str, r: &validate::Res, lib: &[Solid]) {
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

/// run-length form of a sorted list of hull face sizes: "80x3 12x10 30x12"
fn runs(v: &[usize]) -> String {
    let mut out: Vec<String> = Vec::new();
    let mut i = 0;
    while i < v.len() {
        let mut j = i;
        while j < v.len() && v[j] == v[i] { j += 1; }
        out.push(format!("{}x{}", j - i, v[i]));
        i = j;
    }
    out.join(" ")
}

/// A chain that closed exactly, with its centre: end piece `e` of the node's joint on its axis `xi`.
fn hit(ctx: &mut Ctx, centre: V3, df: V3, e: &Placed, xi: usize) {
    let w = ctx.w;
    let (la, lb) = (&w.fr.lines[ctx.a], &w.fr.lines[e.axes[xi].0]);
    ctx.hits += 1;
    if ctx.skip == 1 { return; }
    ctx.pieces.push((e.solid, Xf { r: e.xf.r, t: add(e.xf.t, df) }));
    if piece_dead(w.lib, &w.fr.gf, centre, &ctx.pieces, ctx.pieces.len() - 1) { ctx.count("overlap-end", 1); ctx.pieces.pop(); return; }
    ctx.sc.grp.clear();
    for g in &w.fr.gf { ctx.sc.grp.push(Xf { r: *g, t: sub(centre, mv(g, centre)) }); }
    let res = validate::validate(w.lib, &ctx.pieces, centre, true, &mut ctx.sc);
    match res {
        Err(why) => ctx.count(why, 1),
        Ok(r) => {
            ctx.count("valid", 1);
            if r.a_viol == 0 && r.q_ok {
                ctx.count("RAQT", 1);
                let lib = w.lib;
                let names: Vec<String> = r.counts.iter().map(|(s, c)| format!("{}x{}", c, lib[*s].name)).collect();
                let (mut m1, mut m3) = (0.0, 0.0);
                for p in &r.pts { let dd = dist(*p, centre); m1 += dd; m3 += dd * dd * dd; }
                let sig = format!("{} {} {} {} {} {} {} {:.4} {:.3} {:.2} {}", r.gorder, r.genus, r.nv, r.ne, r.nf, r.a_viol, r.q_missing, r.rcirc, m1, m3, names.join("+"));
                let sig = if std::env::var("WIDE_SIG").is_ok() { format!("{} q{} h{:?}", sig, r.q_edges, r.hull_faces) } else { sig };
                let mut sh = ctx.out.lock().unwrap();
                if sh.seen.insert(sig.clone()) {
                    ctx.found += 1;
                    let hf: Vec<String> = r.hull_faces.iter().map(|n| n.to_string()).collect();
                    let hull = format!("R {:.4} rin {:.4} faces {}", r.rcirc, r.rin, runs(&r.hull_faces));
                    *sh.hulls.entry(hull).or_insert(0) += 1;
                    let id = sh.n;
                    sh.n += 1;
                    let mut chain = ctx.seed_desc.clone();
                    for (pe, x) in &ctx.path { chain += &format!(" > {}[f{} k{} > f{}]", lib[pe.solid].name, pe.f, pe.m, pe.exits[*x].h); }
                    chain += &format!(" > {}[f{} k{} ax{}]", lib[e.solid].name, e.f, e.m, lb.order);
                    writeln!(sh.tsv, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}",
                        id, "RAQT", r.gorder, r.genus, r.npieces, r.a_viol, r.q_missing, r.q_edges,
                        if r.hull_regular { "regular" } else { "irregular" }, r.rin, r.rcirc, r.rin / r.rcirc,
                        hf.join(","), r.nv, r.ne, r.nf, names.join("+"), chain).unwrap();
                    let rj: Vec<String> = ctx.pieces.iter().map(|(s, x)| format!("{{\"solid\":\"{}\",\"xf\":{}}}", lib[*s].name, xf_json(x))).collect();
                    let gens = [Xf { r: w.fr.gf[la.rot], t: sub(centre, mv(&w.fr.gf[la.rot], centre)) }, Xf { r: w.fr.gf[lb.rot], t: sub(centre, mv(&w.fr.gf[lb.rot], centre)) }];
                    let gj: Vec<String> = gens.iter().map(xf_json).collect();
                    writeln!(sh.jsonl, "{{\"id\":{},\"good\":true,\"group\":{},\"genus\":{},\"centre\":[{:.15e},{:.15e},{:.15e}],\"reps\":[{}],\"gens\":[{}]}}",
                        id, r.gorder, r.genus, centre[0], centre[1], centre[2], rj.join(","), gj.join(",")).unwrap();
                    write_off(&format!("{}/off/{:06}.off", sh.dir, id), &r, lib);
                    writeln!(sh.log, "sig {}\t{}", id, sig).unwrap();
                }
            }
        }
    }
    ctx.pieces.pop();
}

/// The end pieces of one joint whose vertex 0 is at `d` (exact) = `df`. One hash lookup per end
/// line, on the exact offset of the joint along the normal of the plane of the two axes. What
/// is found shares alpha, hence the centre, in runs; a run whose centre already kills the chain
/// so far is skipped whole.
fn ends<'a>(ctx: &mut Ctx<'a>, tab: &'a PortTab, d: &ZV, df: V3) {
    let w = ctx.w;
    let seed_c = ctx.pieces[0].1.t;
    for (ln, vals) in &tab.jlines[ctx.slot] {
        let ln = *ln;
        let pr = w.pairs[ctx.a][ln].as_ref().unwrap();
        // floating-point look first: is any key of this line within 1e-7 of what is wanted?
        let wf = -dot(df, pr.mf);
        let k = vals.partition_point(|v| *v < wf - 1e-7);
        if k == vals.len() || vals[k] > wf + 1e-7 { continue; }
        let want = zneg(&zdot(d, &pr.m));
        let list = match tab.join[ctx.slot].get(&zhash(ln as u64, &want)) { Some(x) => x, None => continue };
        let ad = zdot(d, &pr.fa);
        let mut i = 0;
        while i < list.len() {
            // entries that only share the hash
            if list[i].ln as usize != ln || list[i].key != want { i += 1; continue; }
            let mut j = i + 1;
            while j < list.len() && list[j].ln as usize == ln && list[j].key == want && list[j].ap == list[i].ap { j += 1; }
            let n = (j - i) as u64;
            let alpha = ZKey(zsum(&ad, &list[i].ap));
            let gi = match ctx.gid.get(&alpha) {
                Some(g) => *g,
                None => { let g = ctx.cen.len() as u32; ctx.cen.push(scale(ctx.ua, -zf(&alpha.0, 1.0) * ctx.ascale)); ctx.gid.insert(alpha, g); g }
            };
            let centre = ctx.cen[gi as usize];
            // a piece sitting on the centre gives a star of arms, not a shell
            let s = dist(centre, seed_c);
            if s < 1e-6 { ctx.count("on-centre", n); i = j; continue; }
            if s > w.cfg.maxrad { ctx.count("too-far", n); i = j; continue; }
            if ctx.prefix_dead(gi) { ctx.count("overlap-prefix", n); i = j; continue; }
            for je in &list[i..j] {
                let e = &tab.ents[je.ei as usize];
                // the same toroid comes from the other end of the chain, with this piece as the seed
                if ctx.ordered && w.fr.lines[ln].order >= 3 && e.solid < ctx.pieces[0].0 { ctx.count("other-end", 1); continue; }
                let db = dist(centre, add(e.xf.t, df));
                if db < 1e-6 { ctx.count("on-centre", 1); continue; }
                if db > w.cfg.maxrad { ctx.count("too-far", 1); continue; }
                hit(ctx, centre, df, e, je.xi as usize);
            }
            i = j;
        }
    }
}

fn dfs<'a>(ctx: &mut Ctx<'a>, p: u32, d: &ZV, df: V3, depth: usize, any_left: usize) {
    let w = ctx.w;
    let tab = w.tab(p);
    ctx.nodes += 1;
    if ctx.skip != 2 { ends(ctx, tab, d, df); }
    if depth >= w.cfg.depth { return; }
    let u = ctx.uf;
    for e in &tab.ents {
        if !w.cfg.linkok[e.solid] { continue; }
        let cl = add(e.xf.t, df);
        let off = sub(cl, scale(u, dot(cl, u)));
        if dot(off, off) > w.cfg.maxrad * w.cfg.maxrad { continue; }
        let il = w.lib[e.solid].inr;
        if ctx.pieces.iter().any(|&(s, x)| { let r = il + w.lib[s].inr - 1e-4; let dd = sub(cl, x.t); let d2 = dot(dd, dd); d2 > 1e-10 && d2 < r * r }) { continue; }
        let mut pushed = false;
        for (xi, ex) in e.exits.iter().enumerate() {
            let free = if w.cfg.struts { ex.strut } else { ex.through };
            if !free && any_left == 0 { continue; }
            if !pushed { ctx.push((e.solid, Xf { r: e.xf.r, t: cl })); pushed = true; }
            ctx.path.push((e, xi));
            dfs(ctx, ex.port, &zadd(d, &ex.off), add(df, ex.offf), depth + 1, if free { any_left } else { any_left - 1 });
            ctx.path.pop();
        }
        if pushed { ctx.pieces.pop(); }
    }
}

/// Seeds: every active solid in every pose in which one of its own axes is the first 5-fold (or
/// 3-fold) line of the frame and one of its faces is a joint, one per class under the rotations
/// of the frame that keep that line.
fn seeds(w: &World, orders: &[usize], only: &Option<Vec<String>>) -> Vec<Seed> {
    let (fr, lib) = (w.fr, w.lib);
    let mut out: Vec<Seed> = Vec::new();
    let mut seen: HashSet<(usize, u32, V3K, Vec<V3K>)> = HashSet::new();
    for &a in &w.seed_lines {
        let la = &fr.lines[a];
        if !orders.contains(&la.order) { continue; }
        // the rotations of the frame that keep the line (as a line)
        let keep: Vec<usize> = (0..60).filter(|&g| { let v = mvk(&fr.g[g], &la.u); v == la.u || v == vneg(&la.u) }).collect();
        for (si, s) in lib.iter().enumerate() {
            if !w.cfg.active[si] { continue; }
            if let Some(o) = only { if !o.contains(&s.name) { continue; } }
            for (pi, port) in fr.ports.iter().enumerate() {
                for &(f, m) in &s.flags {
                    if s.faces[f].len() != port.k { continue; }
                    // floating-point look first: is an own axis on the line in this pose?
                    let fs = &s.frames[f][m].r;
                    let e1 = unit(sub(port.pf[0], port.cf));
                    let r = mmul(&from_cols(e1, cross(port.nf, e1), port.nf), &mt(fs));
                    if !s.axes.iter().any(|&(u, ord)| ord % la.order == 0 && dot(mv(&r, u), la.uf).abs() > 1.0 - 1e-9) { continue; }
                    let pl = place(fr, lib, w.models, pi as u32, si, f, m, false, true);
                    let q = match pl.axes.iter().find(|(ln, _)| *ln == a) { Some((_, q)) => *q, None => continue };
                    // canonical under the rotations that keep the line
                    let own = { let mut v: Vec<V3K> = pl.pv.iter().map(|x| vsub(x, &q)).collect(); v.sort(); v };
                    let d0 = vneg(&q);
                    let mine = (pi as u32, d0, own.clone());
                    let mut least = true;
                    for &g in &keep[..] {
                        let gm = &fr.g[g];
                        let ge: Vec<V3K> = port.e.iter().map(|x| mvk(gm, x)).collect();
                        let (pp, j) = fr.port_of(&ge).expect("the image of a joint is not a joint");
                        let mut v0 = d0;
                        for i in 0..j { v0 = vadd(&v0, &port.e[i]); }
                        let mut gv: Vec<V3K> = own.iter().map(|x| mvk(gm, x)).collect();
                        gv.sort();
                        if (pp, mvk(gm, &v0), gv) < mine { least = false; break; }
                    }
                    if !least || !seen.insert((si, mine.0, mine.1, mine.2)) { continue; }
                    out.push(Seed { pl, line: a, q, port: pi as u32 });
                }
            }
        }
    }
    out
}

fn pairs_raw(raw: &[Vec<Option<(V3K, V3K)>>], lm: i64, lf: i64) -> Vec<Vec<Option<Pair>>> {
    raw.iter().map(|row| row.iter().map(|x| x.as_ref().map(|(m, fa)| Pair { m: q3(m, lm), fa: q3(fa, lf), mf: vf(m) })).collect()).collect()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (mut depth, mut any, mut maxrad, mut maxpieces) = (2usize, usize::MAX, f64::MAX, usize::MAX);
    let mut threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    let (mut out, mut solids_path) = ("out-exact".to_string(), "solids.txt".to_string());
    let (mut only, mut seeds_only, mut links): (Option<Vec<String>>, Option<Vec<String>>, Option<Vec<String>>) = (None, None, None);
    let mut maxfaces = usize::MAX;
    let mut range: Option<(usize, usize)> = None;
    let mut orders = vec![5usize, 3];
    let mut list = false;
    let csv = |s: &str| -> Vec<String> { s.split(',').map(|x| x.to_string()).collect() };
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--depth" => { depth = args[i + 1].parse().unwrap(); i += 1; }
            "--any" => { any = args[i + 1].parse().unwrap(); i += 1; }
            "--max-radius" => { maxrad = args[i + 1].parse().unwrap(); i += 1; }
            "--max-pieces" => { maxpieces = args[i + 1].parse().unwrap(); i += 1; }
            "--max-faces" => { maxfaces = args[i + 1].parse().unwrap(); i += 1; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 1; }
            "--out" => { out = args[i + 1].clone(); i += 1; }
            "--solids" => { solids_path = args[i + 1].clone(); i += 1; }
            "--only" => { only = Some(csv(&args[i + 1])); i += 1; }
            "--seeds" => { seeds_only = Some(csv(&args[i + 1])); i += 1; }
            "--links" => { links = Some(csv(&args[i + 1])); i += 1; }
            "--seed-orders" => { orders = args[i + 1].split(',').map(|x| x.parse().unwrap()).collect(); i += 1; }
            "--seed-range" => { let p: Vec<usize> = args[i + 1].split(':').map(|x| x.parse().unwrap()).collect(); range = Some((p[0], p[1])); i += 1; }
            "--list" => list = true,
            x => panic!("unknown argument {}", x),
        }
        i += 1;
    }
    if any > depth { any = depth; }
    let t0 = std::time::Instant::now();
    let lib = solids::load(&solids_path);
    let fr = Frame::new();
    let models = model::build(&lib, &fr);
    let struts = links.as_ref().map_or(false, |l| l.len() == 1 && l[0] == "struts");
    let active: Vec<bool> = lib.iter().enumerate().map(|(si, s)| models[si].is_some() && s.faces.len() <= maxfaces && only.as_ref().map_or(true, |o| o.contains(&s.name))).collect();
    let linkok: Vec<bool> = lib.iter().map(|s| match &links { None => true, Some(_) if struts => true, Some(l) => l.contains(&s.name) }).collect();
    let cfg = Cfg { depth, any, struts, maxrad, maxpieces, active, linkok };
    let seed_lines: Vec<usize> = [5usize, 3, 2].iter().map(|o| fr.lines.iter().position(|l| l.order == *o).unwrap()).collect();
    // D = beta u_b - alpha u_a with x = D.u_a, y = D.u_b: alpha = (y ab - x bb) / det
    let raw: Vec<Vec<Option<(V3K, V3K)>>> = (0..31).map(|a| (0..31).map(|b| {
        if !fr.gen60[a][b] { return None; }
        let (la, lb) = (&fr.lines[a], &fr.lines[b]);
        let ab = vdot(&la.u, &lb.u);
        let inv = la.uu.mul(&lb.uu).sub(&ab.mul(&ab)).inv();
        Some((vcross(&la.u, &lb.u), vscale(&vsub(&vscale(&lb.u, &ab), &vscale(&la.u, &lb.uu)), &inv)))
    }).collect()).collect();
    let lcm = |a: i64, b: i64| { let (mut x, mut y) = (a, b); while y != 0 { let t = x % y; x = y; y = t; } a / x * b };
    let (mut lm, mut lf) = (1i64, 1i64);
    for r in raw.iter().flatten().flatten() { lm = lcm(lm, den(&r.0)); lf = lcm(lf, den(&r.1)); }
    let pairs: Vec<Vec<Option<Pair>>> = pairs_raw(&raw, lm, lf);
    let w = World { lib: &lib, models: &models, fr: &fr, cfg: &cfg, tabs: (0..fr.ports.len()).map(|_| OnceLock::new()).collect(), pairs, lf, seed_lines };
    let nstar = models.iter().filter(|m| m.as_ref().map_or(false, |m| m.star)).count();
    let nexact = models.iter().filter(|m| m.is_some()).count();
    std::fs::create_dir_all(format!("{}/off", out)).unwrap();
    let mut log = std::fs::File::create(format!("{}/run.log", out)).unwrap();
    let say = |log: &mut std::fs::File, s: String| { eprintln!("{}", s); writeln!(log, "{}", s).unwrap(); };
    say(&mut log, format!("settings: depth={} any={} links={} max-radius={} max-pieces={} max-faces={} seed-orders={:?} only={:?} seeds={:?}",
        depth, any, if struts { "struts" } else { "all" }, maxrad, maxpieces, maxfaces, orders, only, seeds_only));
    say(&mut log, format!("solids: {} of {} have exact coordinates ({} on the star, {} as compounds of those); {} active", nexact, lib.len(), nstar, nexact - nstar, cfg.active.iter().filter(|x| **x).count()));
    let mut by = [0usize; 11];
    for p in &fr.ports { by[p.k] += 1; }
    say(&mut log, format!("joints: {} (by polygon size {:?})", fr.ports.len(), frame::SIZES.iter().map(|k| (*k, by[*k])).collect::<Vec<_>>()));
    if list {
        for (si, s) in lib.iter().enumerate() {
            println!("{}\t{}", s.name, match &models[si] { Some(m) if m.star => "star", Some(_) => "compound", None => "outside" });
        }
    }
    let all = seeds(&w, &orders, &seeds_only);
    say(&mut log, format!("seeds: {} ({:.1} s to set up)", all.len(), t0.elapsed().as_secs_f64()));
    if list {
        for (i, sd) in all.iter().enumerate() { println!("seed {}\t{}\tax{}\tf{}\tjoint {}", i, lib[sd.pl.solid].name, fr.lines[sd.line].order, sd.pl.f, sd.port); }
        return;
    }
    let (lo, hi) = range.unwrap_or((0, all.len()));
    // a chain between two pieces that can both be seeds is found from both ends; keep one
    let ordered = seeds_only.is_none() && orders.contains(&5) && orders.contains(&3) && std::env::var("EXACT_BOTH_ENDS").is_err();
    let mut tsv = std::fs::File::create(format!("{}/results.tsv", out)).unwrap();
    writeln!(tsv, "id\tclass\tgroup\tgenus\tpieces\tA_viol\tQ_missing\tQ_edges\thull\trin\trcirc\troundness\thull_faces\tV\tE\tF\tcontent\tchain").unwrap();
    let jsonl = std::fs::File::create(format!("{}/results.jsonl", out)).unwrap();
    let shared = Mutex::new(Out { seen: HashSet::new(), tsv, jsonl, log, n: 0, reasons: BTreeMap::new(), hulls: BTreeMap::new(), dir: out.clone() });
    let next = AtomicUsize::new(lo);
    let (tn, th) = (Mutex::new((0u64, 0u64)), ());
    let _ = th;
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                let mut ctx = Ctx { w: &w, sc: validate::Scratch::default(), reasons: BTreeMap::new(), a: 0, slot: 0, seed_desc: String::new(), uf: [0.0; 3], ua: [0.0; 3], ascale: 1.0 / (L as f64 * w.lf as f64),
                    pieces: Vec::new(), path: Vec::new(), nodes: 0, hits: 0, found: 0, out: &shared, gid: HashMap::default(), cen: Vec::new(), stat: Vec::new(), stamp: Vec::new(), clock: 0, ordered, skip: std::env::var("EXACT_SKIP").ok().and_then(|x| x.parse().ok()).unwrap_or(0) };
                ctx.sc.max_pieces = maxpieces;
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= hi.min(all.len()) { break; }
                    let sd = &all[i];
                    let ts = std::time::Instant::now();
                    let (n0, h0, f0) = (ctx.nodes, ctx.hits, ctx.found);
                    ctx.a = sd.line;
                    ctx.slot = w.seed_lines.iter().position(|l| *l == sd.line).unwrap();
                    ctx.uf = fr.lines[sd.line].uf;
                    ctx.ua = vf(&fr.lines[sd.line].u);
                    ctx.gid.clear();
                    ctx.cen.clear();
                    for m in ctx.stat.iter_mut() { m.clear(); }
                    let qf = vf(&sd.q);
                    ctx.seed_desc = format!("{}[ax{} f{}]", lib[sd.pl.solid].name, fr.lines[sd.line].order, sd.pl.f);
                    ctx.pieces.clear();
                    ctx.path.clear();
                    ctx.push((sd.pl.solid, Xf { r: sd.pl.xf.r, t: sub(sd.pl.xf.t, qf) }));
                    dfs(&mut ctx, sd.port, &zv(&vneg(&sd.q)), scale(qf, -1.0), 0, any);
                    let mut sh = shared.lock().unwrap();
                    let line = format!("seed {} {} ax{} f{}: nodes {} closed {} new {} in {:.2} s", i, lib[sd.pl.solid].name, fr.lines[sd.line].order, sd.pl.f, ctx.nodes - n0, ctx.hits - h0, ctx.found - f0, ts.elapsed().as_secs_f64());
                    eprintln!("{}", line);
                    writeln!(sh.log, "{}", line).unwrap();
                }
                let mut sh = shared.lock().unwrap();
                for (k, v) in &ctx.reasons { *sh.reasons.entry(*k).or_insert(0) += *v; }
                let mut t = tn.lock().unwrap();
                t.0 += ctx.nodes;
                t.1 += ctx.hits;
            });
        }
    });
    let mut sh = shared.lock().unwrap();
    let t = tn.lock().unwrap();
    let mut lines = vec![format!("done seeds {}..{} of {}: nodes {} closed {} results {} in {:.1} s wall", lo, hi.min(all.len()), all.len(), t.0, t.1, sh.n, t0.elapsed().as_secs_f64())];
    lines.push(format!("reasons {:?}", sh.reasons));
    for (h, c) in &sh.hulls { lines.push(format!("hull {}: {} toroids", h, c)); }
    for l in lines { eprintln!("{}", l); writeln!(sh.log, "{}", l).unwrap(); }
}
