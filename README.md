# webb-toroids

Search for Webb-style Stewart toroids: polyhedra that are (R) regular-faced, (A) free of coplanar
adjacent faces, (Q) quasi-convex (every convex hull edge is an edge of the toroid) and (T) of genus
at least 1 without self-intersection, where the convex hull is equilateral but may have irregular
faces. Only octahedral and icosahedral symmetry is searched.

## Build

With [mise](https://mise.jdx.dev), which installs Rust and Python and creates `.venv`:

    mise install
    mise run build

Other tasks: `mise run check runs/t1/off/*.off` and `mise run viewer` (both install numpy and
scipy from `requirements.txt` first).

Without mise it needs a stable Rust toolchain (edition 2021, no crate dependencies):

    cargo build --release

The binary is `target/release/webb-toroids`. It reads `solids.txt` from the current directory
(override with `--solids PATH`).

`.cargo/config.toml` builds for the CPU of the build machine (`-C target-cpu=native`), so the
binary is not portable to older CPUs; delete that file for a generic build. The hot loops in
`src/simd.rs` are written as fixed-width lane blocks over structure-of-arrays vertex tables and
are vectorised by the compiler: NEON on Apple Silicon, AVX2 or AVX-512 on x86-64. There are no
intrinsics and no crate dependencies.

The Python scripts need Python 3 with `numpy` and `scipy`.

## Run

The resumable way, as a mise task:

    mise run search 2 0                  # depth 2, no arbitrary links -> runs/d2a0
    mise run search 3 0 --min-group 60   # extra flags pass through   -> runs/d3a0-g60

The task builds first, names the output directory from its arguments, uses every CPU, and
resumes: stop it with Ctrl-C and run the same command again to continue. Progress goes to the
terminal and to `run.log` in the output directory.

Add `--push` to commit the run's directory and push it when the run completes (`--commit` to
commit only; `SEARCH_PUSH=1` in the environment does the same as `--push`). A run that was
interrupted is not committed.

Directly:

    target/release/webb-toroids --depth 1 --any 0 --out runs/t1

| flag | meaning | default |
| --- | --- | --- |
| `--depth D` | most links in a chain between the two axis pieces | 2 |
| `--any K` | how many of those links may be arbitrary solids; the rest must be entered and left through antiparallel faces | 1 |
| `--min-group N` | 24 keeps octahedral and icosahedral, 60 icosahedral only | 24 |
| `--near N` | also keep results with up to N hull edges missing (turns off the pre-screen) | 0 |
| `--links a,b,c` | solids allowed as links; `struts` makes the free links prisms and antiprisms (cube and octahedron included) passed base to base, so chains are straight struts; `--any K` then allows K other pieces in the chain as bends. End pieces are not restricted | all |
| `--max-faces N` | use only solids with at most N faces | all |
| `--max-radius R` | drop chains with a piece centre further than R edge lengths from the seed axis or the centre (Webb's toroid: 6.2) | none |
| `--max-pieces N` | reject candidates with more than N pieces (Webb's toroid: 152) | none |
| `--only a,b,c` | restrict the library to these solids (names as in `solids.txt`) | all |
| `--seeds a,b,c` | restrict which solids may be the seed | all |
| `--seed-range A:B` | run seeds A to B-1 only, to split a run | all |
| `--all-seeds` | also search the seeds that are rotated copies of an earlier seed of the run (same toroids, more work: 1,847 seeds instead of 667 on all solids; for checking). `--list-seeds` prints the seed list with, in the last column, the first seed of each seed's class | off |
| `--hull FILE` | pinned search: only toroids whose convex hull is the polyhedron in FILE (one vertex per line, centre at the origin, icosahedral frame of `hulls/`). See "Pinned search" | off |
| `--pin-group 24` | with `--hull`: the hull has octahedral symmetry (4-fold axes along x, y, z) | 60 |
| `--pin-cover` | with `--hull`: validate only chains that reach every vertex orbit of the hull | off |
| `--threads T` | worker threads | all CPUs |
| `--resume` | continue from `checkpoint.txt` in the output directory if there is one; refuses if the settings differ | off |
| `--no-join` | visit the last chain level link by link, as before the join (slower; same results, for checking) | off |
| `--no-suffix-join` | below a chain node with one arbitrary link left, loop over that link as before the suffix join (much slower with `--any 2`; same results, for checking) | off |
| `--old-scan` | run every scan of the join node by node, as before the scan engine (slower with `--any 1` or more; same results, for checking) | off |
| `--table-mem G` | most memory, in GB, for the compound tables of the suffix join; a level that does not fit is not built and the search loops over the links at the nodes that would have used it | 4 |
| `--no-share` | test every hit on its own instead of sharing the chain-prefix screens between hits with the same group (slower; same results, for checking) | off |
| `--no-centre-filter` | put every hit through the group cache and the overlap tests, instead of first dropping those whose pieces must overlap their own images (slower; same results, for checking) | off |
| `--new-hulls FILE` | record one toroid per convex hull, and none on a hull listed in FILE (lines of group, circumradius, inradius, hull face sizes, as `scripts/known_hulls.py` prints them from `runs/`); the rest are counted as `known-hull`. `mise run search` and the queue worker pass this by default, `mise run search ... --all-fillings` turns it off | off |
| `--partials` | also write every collision-free hit, toroid or not, to `partials.tsv` (turns the hull screens off, so slower; large file) | off |
| `--combine DIR` | no search: union pairs of chains from `DIR/partials.tsv` that share seed, group and centre, validate each, write `DIR/combined/` (`--max-pairs N` skips placements with more pairs, default 2,000,000) | |
| `--partial-keys FILE` | with `--partials`: write only placements listed in FILE (lines of seed index, axis index and the three key numbers, i.e. the first five columns of `partials.tsv`) | all |
| `--base-raqt`, `--rounds N`, `--beam K` | with `--combine`: grow toroids instead of pairing everything. Start from each chain that is a toroid by itself, add one chain orbit per round, keep the K unions of highest genus; a union is recorded when it has more holes than what it grew from or a different convex hull | off, 1, 8 |
| `--third L` | with `--combine` (pair mode): two chains from one seed give up to three kinds of node but only two kinds of strut. For every pair whose union is free of collisions, also run straight struts of up to L prisms and antiprisms out of every face of every piece and validate each | 0 (off) |
| `--frames` | also record toroids that pass the hull screens (every hull edge has unit length) but miss some hull edge; the screens stay on, unlike `--near` | off |
| `--decorate FILE --id N` | no search: grow result N of a `results.jsonl` outward. Level 1 puts every solid on every face of every representative piece and takes its orbit under the result's own group; each further level (up to `--depth`) adds another such decoration or a solid on a piece added before. Records only (R)(A)(Q)(T) toroids whose hull differs from the base's and from `--new-hulls`. A decoration need not end on an axis, so this reaches shapes the chain search cannot. Depth 2 on Webb's toroid takes 30 s on 4 cores; `--only` and `--max-faces` limit the solids added | |
| `--outward` | with `--decorate`: every added piece must reach beyond the inscribed sphere of the base hull (needed to make depth 3 affordable) | off |
| `--dec-beam K` | with `--decorate`: beam search instead of everything. Only decorations that reach beyond the old hull; the K states of a level with the smallest share of non-toroid hull edges are extended. Heuristic | 0 (off) |
| `--out DIR` | output directory | `out` |

Output: `results.tsv` (one row per distinct toroid), `results.jsonl` (representative pieces and
group generators), `off/NNNNNN.off` with a `.pieces` file naming the solid behind each face,
`run.log` (progress and reject counts, also on stderr) and `checkpoint.txt` (settings, completed
seeds and result signatures). Without `--resume` an existing output directory is overwritten.
A seed interrupted part-way is redone on resume; its results are not duplicated. After a resume
the reject counts on the `done` line cover the last session only. `WATCH=1` prints live counters
every 10 s, among them the time spent in the join's scans and in the exact tests on what they find.
`SCANSTAT=1` prints, at the end of a run, what the scan engine did: rotation classes, memos and
node scans, and for each of its parts the time and the counts (cells, directions, pairs, pairs
skipped by range, line comparisons, matches). `SCAN_CHECK=1` runs the old scan as well at every
node and reports every candidate only one of the two found (slow; for checking).

Check a result independently (scipy convex hull):

    python3 scripts/check.py runs/t1/off/*.off

Rebuild the viewer page from chosen results:

    python3 viewer/build_viewer.py viewer/picks.json   # writes viewer/index.html

`solids.txt` holds the 5 Platonic, 13 Archimedean and 92 Johnson solids plus prisms and
antiprisms up to 10 sides, with mirror images of the chiral ones (127 in all), at unit edge.
`scripts/prep.py DATA_DIR solids.txt` regenerates it from per-solid JSON files (vertices, edges,
faces, as in tesseralis/polyhedra-viewer) and polishes the coordinates to about 1e-14.

## Background queue

Instead of running jobs by hand, a worker can chip away at a backlog on a couple of cores:

    brew install terminal-notifier   # optional, for notifications with a thumbnail
    mise run queue:install           # macOS: installs and starts a launchd agent, restarts at login
    mise run queue:status            # the queue, what is running, recent log
    mise run queue:add -- 4 1 --links struts --max-radius 6.2 --max-pieces 152
    mise run queue:uninstall         # stop it; the running job resumes next time
    mise run queue:reinstall         # uninstall then install: restart on the latest build
    mise run queue:push              # commit and push runs/ as it is now, the running job included
    mise run queue:run               # or run the worker in the foreground, any OS
    mise run queue:speedtest         # what the background mode costs on this machine (see BACKGROUND)

`queue/jobs.txt` is the backlog, one `mise run search` argument list per line, worked top to
bottom. It is tracked in git and the worker pulls before each job, so jobs pushed to the repo
are picked up without touching the machine. A job is finished once its `run.log` has a `done`
line; finished runs are committed locally. Everything is resumable: stopping the worker, a
reboot or a crash loses at most the seeds in flight.

Settings go in `queue/config.local` (see `queue/config.example`): `THREADS` (default 2),
`BACKGROUND`, `PULL`, `PUSH` (push finished runs, off by default), `NOTIFY`. After a change,
`mise run queue:reinstall`.

`BACKGROUND=1` (the default) runs the search at macOS background QoS (`taskpolicy -b`, and a
launchd agent of type Background). That is quiet, and slow: background work is kept on the
efficiency cores, at a clock near idle, and is never moved to a performance core even when
those are free. So in this mode more `THREADS` than the machine has efficiency cores (4 on an
M4 Max) gain nothing. `BACKGROUND=0` runs it under plain `nice` instead (launchd agent of type
Interactive, which means "no limits"): the performance cores are used and the fans will run.
`mise run queue:speedtest` times one fixed search in both modes (a few minutes), so the choice
can be made on numbers from the machine itself. It runs from the terminal, so it does not cover
the launchd half; Activity Monitor's CPU History window shows which cores the installed worker
is on.

`mise run queue:notify-test` sends one notification with a thumbnail straight away and says which
backend it used, so you can check the setup without waiting for a find.

While a job runs, `scripts/queue_notify.py` looks once a minute for results that no other run
under `runs/` has, and posts one desktop notification for them with a thumbnail of the simplest
(`scripts/render.py`, a small numpy rasteriser). Thumbnails and logs are in `queue/state/`.

Not tested on macOS by the author of this section: the launchd agent, `taskpolicy` and the
notification itself. The worker loop, naming, novelty check, thumbnails and commits were
tested on Linux. If the repository lives under Documents, Desktop or Downloads, macOS may
block a launchd agent from reading it until bash is given Full Disk Access.

## Profiling

    mise run profile            # bent chains, 2 threads, 20 s of samples
    mise run profile struts 2 60

builds a second binary under `target/profiling` (line tables on, feature `prof` keeps the
mid-level functions out of line so they show up separately), runs a fixed workload, samples it
(`sample` on macOS, `perf` on Linux) and writes a text report to `profiles/`, with the search's
own per-reason cpu counters at the end. Workloads: `bent`, `struts`, `straight`.

## How it works

A seed solid sits on one of its own rotation axes of order 3, 4 or 5. A chain of solids glued
face to face leaves one of its faces. The chain is a hit when its last solid has one of its own
axes meeting the seed's axis at an angle that occurs between axes of the octahedral or
icosahedral group. The two axis rotations generate the group and the orbit of the chain is the
candidate. Candidates are then checked for overlap (separating axes, f64 with 1e-7 tolerance),
improper contact, closed manifoldness, genus, (A) and (Q).

Almost all the time goes into rejecting candidates, so the cheap necessary conditions for (Q)
run first and never build the candidate: the orbit is kept as piece centres, and each test
turns its directions into a solid's own frame and runs on that solid's vertex table. In order:
inscribed spheres overlapping; the cone of unit edges at the outermost vertex; then, edge by
edge from the outside in, the hull faces through that edge must have unit sides. Edges that a
piece's own symmetry carries onto one another are tested once. Only survivors are placed,
collision-tested and meshed.

The last chain level is a join rather than a loop. Links that leave through the same polygon
with the same rotation see the seed axis in the same direction, so they are grouped; the end
pieces' axis directions are stored once each. For each group one vector pass bins the angle
between the seed axis and every stored direction, and only pairs at an allowed angle whose axes
are also coplanar are looked at further. The pairs that survive are exactly the ones the plain
loop would have reached, in the same order (`--no-join` runs the plain loop for comparison).
Directions that coincide across groups, or are opposite, are merged into one table per polygon,
so the vector pass runs once per chain node over about 2.5 times fewer entries.

Tables of 8192 directions or more are stored cell by cell of a cube-map grid, about 32 to a cell.
The vector pass then runs over the cell centres against the allowed angle bins widened by the
cell size, and only cells that can hold a match are opened, on a compact single-precision copy.
Seeds that are all scan (many have no hit at all on all-solid runs) take a third to a quarter of
the time. `NO_GRID=1` gives the full pass for comparison; results and reject counts are the same.

With `--any 2` nearly all of the tree used to be two arbitrary links in a row: at a node with one
arbitrary link left the search looped over every link X (34,000 behind a triangle on all solids)
only to find, almost always, nothing below it. That loop is gone (the suffix join). What can still
follow such a node is some through links, at most one arbitrary link X, more through links, and
the end piece. Through links are few (two per polygon with `--links struts`) and are still
walked. For X the join above is run on compound links: a table of every (X, T1, .., Tj), X
arbitrary and the T through links, with the composite exit transform of the whole run, built
exactly like the single-link tables, one table level per j. One scan per level at the node gives
every (compound link, end piece) pair that can be a hit. Those are then sorted by X and put
through the exact tests where the loop would have met them: X by X in list order, each link
placed and pruned as before, the per-node cache reset at the same chain nodes. The hits are
therefore the same, in the same order, with the same outcome; `results.tsv`, `results.jsonl`
and the reject counts do not change, except `pruned-subtrees` and `seed-overlap` (links without
candidates are never looked at, and a scan drops some seed overlaps before they are counted).
`--no-suffix-join` runs the loop for comparison.

Level j of the compound tables is about 2^j times the size of the single-link tables with
`--links struts`, and far larger without (every pair of opposite parallel faces is a through
link then). A job uses levels 1 to `--depth` minus `--any`. They are built at start-up, lowest
first, for as long as everything fits in `--table-mem`; the log says what was built. At a node
that needs a level that is missing the search loops over the links as before, which costs little
when it only happens near the root. On all 127 solids level 1 (all that `--depth 3 --any 2`
needs) holds 9.4 million directions in 0.63 GB and takes 9 s to build.

A scan has a part that depends only on the direction in which the chain node sees the seed
axis, and nodes share that direction: the children of a node through links with the same
rotation (a rotation class: on all solids the 34,405 links behind a triangle fall into 9,461
classes, the 20,639 behind a pentagon into 2,403) and, below them, their children through the
same through link. The scan engine (`src/scan.rs`) therefore takes the children of a node one
rotation class at a time and does the shared part once per class and table: which merged
directions are at an allowed angle (blocks of grid cells, then cells, then directions), and for
every (rotation class of the table, end direction) pair among them that the seed can use, the
normal of the plane through the two axes and a range of the node's offset along that normal
outside which the pair has no match. What is left per node is one pass over those ranges and,
for the few pairs in range, the rows of the class against the axis lines of the direction. The
candidates are those of the node-by-node scan (same tests, same tolerances), in the same order,
so everything after the scan is unchanged; within one parent the children are visited class by
class instead of in list order, which changes nothing at any one chain node. It does change the
order in which results come, and the first to come is the one written for a signature (its
chain) and, under `--new-hulls`, for a hull (which toroid). So with the engine on, a seed's
results are held in memory and written when the seed is finished, in the order the node-by-node
search finds them: ids, chains and the toroid kept for each hull are those of `--old-scan` (with
several threads the order of seeds varies from run to run, as it always did). A seed's results
reach the output files only at its end. `--old-scan` runs the scans node by node for comparison.
A seed beyond the engine's packing limits (more than 32 allowed angles, polygons over 15 sides,
65,536 or more directions or 2^28 (angle, axis line) pairs per polygon; no job of the 127 solids comes near them) runs the old scan; the
run log says so once, and the end of the run gives the number of such seeds.

A seed's nearest copy sits on the neighbouring axis of the same order, so below a closed-form
distance from the centre their inscribed spheres overlap whatever the chain does. Those centres
are rejected before the group is built (`seed-overlap`), and a seed for which that distance
exceeds `--max-radius` is skipped (`seed-dead`).

The seed list holds every rotation axis of every solid whose order is a multiple of 3, 4 or 5
and, under each axis, every face up to the rotations that keep that axis. Many of these seeds are copies of one
another: a rotation of the solid that takes one seed's axis and exit face to another's takes the
whole search with it, chain by chain, so the two find the same toroids, turned. Only the first
seed of each such class is searched. Its copies are marked finished at start-up: `seed-congruent`
in the `done` line, and in `checkpoint.txt` a line `congruent N M` (seed N is covered by seed M)
before `seed N`. On all 127 solids 667 of the 1,847 seeds are searched (with `--max-radius 9
--min-group 60`: 548 of the 1,552 that are not dead). The set of toroids found is the same; the counts of hits, `valid` and `RAQT` fall,
because a toroid is no longer found once for every copy of its seed. A copy is skipped only when
the first seed of its class is part of the same run, so a `--seed-range` that begins inside a
class still searches the copies it holds, and no range finds less than it did. Seed numbers do
not change, and a run begun by an older build resumes as it is: the seeds it finished stay
finished, its open copies are marked. `--all-seeds` searches every seed as before; it will not
resume a directory in which copies were skipped. `--partials` (its placements are filed under
the seed's axis number) and the benchmark aid `SAMPLE_L1` search every seed too. `REV_AXIS=1`
runs the search with every seed axis pointing the other way, for checking: the list stores one
direction per axis line, a rotation may give the other, and the hits and results must not
depend on which.

Many hits at one chain node generate the same group, and most of them fail on what the chain
so far does under that group, whatever is attached afterwards. So per node and group the
prefix is tested once: if its orbit overlaps itself or is too big, every hit with that group is
dropped; if it fails the outermost-vertex screen, a hit is dropped when its remaining pieces lie
closer to the centre than that vertex and put no vertex one edge length from it (then the full
orbit fails the same screen at the same vertex). Everything else takes the normal path, so the
results are the same (`--no-share` to compare; `SHARE_CHECK=1` asserts that hits sharing a cache
entry really have the same group). In the `done` line these show as `prefix-overlap` and
`prefix-q`.

The same cache keeps the prefix's orbit. A hit that is not dropped outright runs the screens on
that orbit plus its own remaining pieces, which is most of the per-hit cost saved; one that passes
them is validated again from scratch, so nothing recorded depends on the cache. One visible side
effect: when a link's centre lies on a rotation axis, the cached and the fresh orbit keep
differently turned copies of it, and a few rejections per 10,000 move between `q-prescreen` and
`q-proxy`. Both are rejections either way.

Most hits of an icosahedral job are dead for a simpler reason, and the centre filter
(`src/centre.rs`) drops them at the top of the exact tests, before the end piece is placed and
before the group, its cache key or the cache are touched. A piece too close to the group centre
for its size meets one of its own 59 images: its inscribed sphere overlaps the image's, which is
the first thing `validate` would find. The filter decides that from the hit's two axes, the centre
and the piece centres. Without knowing how the group is turned about either axis, a table gives
the largest distance a point at a given angle from an n-fold axis can have to its nearest image;
with both axes the group is known, and each of its 31 axes gives the distance to the image under
its own rotation exactly. The same few numbers place the copies of the seed (on every axis of its
order) and of the end piece, which a link or the end piece may also overlap. Every test names a
group element and two pieces that the inscribed-sphere rule rejects with room to spare (2e-5 and
more; the comments in `src/centre.rs` have the argument and the margins), so nothing is dropped
that would not have been rejected as `prefix-overlap`, `prefix-q`, `overlap-quick`,
`overlap-centre` or `overlap-sphere`. A dropped hit is counted as `centre-overlap` instead of as a
hit: `hits` plus `centre-overlap` is what `hits` was. The group cache keeps what its first hit
left in it, so a dropped hit that might have been the first with its group at a chain node is
noted (five numbers), and if a hit that is kept asks for that group the entry is filled from the
note, as the dropped hit would have filled it. The outcome of every hit that is kept is therefore
what it was, count for count.

The filter acts on the icosahedral recipes only. A job with `--min-group 24` also has octahedral
hits; those take the unfiltered path. `--no-centre-filter` turns it off. Switches in the
environment, for checking and measuring it: `CENTRE_CHECK=N` drops nothing, tabulates the tests
that fire against what then becomes of the hit (`centre-check.tsv` has the table by set of
tests), and for every N-th condemned hit builds the group and applies the inscribed-sphere rule
to all pairs of pieces directly (`escapes` must be 0); it also checks the tables against the
group's 60 elements at start-up. `CENTRE_KEEPCACHE=1` lets a condemned hit fill its cache entry
on the spot, exactly as without the filter, before it is dropped. `CENTRE_NOLOG=1` keeps no notes
(a few rejections may then move between `q-prescreen` and `q-proxy`, as above).
`CENTRE_NOEXACT=1` leaves out the tests that need the group's 31 axes. `CENTRE_TIME=K` runs the
tests K times per hit and drops nothing. `CENTRE_LOGCAP=N` bounds the notes of one chain node
(64 bytes each, default 1,048,576); a dropped hit that finds the list full fills its cache entry on
the spot, so the outcomes do not depend on the bound.

## Pinned search

`--hull FILE` turns the search round: the convex hull is given, so the group and its 31 axes are
known before the first piece is placed. A seed is placed in every pose in which it sits on a 3- or
5-fold axis and touches the hull at a vertex off that axis. Every link is then tested as soon as
it is placed, against the hull planes and against its own 59 images, and a chain closes when its
end piece's axis is a group axis. The pinned piece may also be a link in the middle (two arms).
The other flags mean what they mean in the open search.

    target/release/webb-toroids --depth 3 --any 2 --links struts --min-group 60 \
        --max-radius 9 --max-pieces 400 --hull hulls/h35-R6.1641-V240.txt --out runs/pin-h35

`hulls/` holds the unit-edge icosahedral hulls of circumradius up to 9 on the 61-line star
(`index.tsv` lists them; h23 is the prism-free hull, h35 is Webb's). On the two known hulls the
pinned search finds what the open search finds: the 31-solid benchmark, 73 of 73, in 13 s against
535 s, and all 109 results of the heaviest seed in 8 s against 4,451 s.

What it covers: toroids with a piece on a 3- or 5-fold axis that touches the hull at an off-axis
vertex. Every known icosahedral toroid has one; that every toroid must is argued, not proven. The
congruent-seed cut, the scan engine and the centre filter are off under `--hull`.

## Included runs

- `runs/t1`: one through-link, all solids. Complete.
- `runs/t2c`: two through-links on a hand-picked set of 31 solids. Complete. Run with `--depth 2 --any 0 --only`
  `pentagonal-rotunda,pentagonal-prism,pentagonal-antiprism,tridiminished-icosahedron,augmented-tridiminished-icosahedron,metabidiminished-icosahedron,pentagonal-pyramid,gyroelongated-pentagonal-pyramid,elongated-pentagonal-pyramid,pentagonal-cupola,icosidodecahedron,dodecahedron,icosahedron,decagonal-prism,decagonal-antiprism,triangular-prism,cube,octahedron,tetrahedron,square-pyramid,square-cupola,triangular-cupola,square-antiprism,cuboctahedron,hexagonal-prism,octagonal-prism,truncated-tetrahedron,gyrobifastigium,elongated-square-pyramid,bilunabirotunda,triangular-hebesphenorotunda`
- `runs/t2`: two through-links, all solids. Stopped after 90 of 1847 seeds.
- `runs/d2a2-c31`: two arbitrary (bent) links on the 31-solid set of `t2c`, `--max-radius 6.2 --max-pieces 152`.
  Complete, 79 results. `scripts/check.py` agrees on 78; it reports 4 missing hull edges on 000019, where it splits 2 of
  the 30 octagonal hull faces, which looks like a hull-merging artefact and is not resolved.
- `runs/d2a2-f14-r6.2-p152`: two bent links on the 47 solids with at most 14 faces (`mise run search 2 2 --max-faces 14
  --max-radius 6.2 --max-pieces 152`). Complete, 120 results, all pass `scripts/check.py`.
- `runs/d3a0-r6.2-p152`: complete (finished on a second machine), 33 results, the same as `runs/d2`.
- `runs/d8a0-struts-r6.2-p152`: straight struts of up to 8 prisms and antiprisms between any two end pieces
  (`mise run search 8 0 --links struts --max-radius 6.2 --max-pieces 152`). Complete in seconds, 14 results, all already in
  `runs/d2`. Struts up to 12 long with radius up to 12 and no piece limit give the same 14.
- `runs/d3a1-struts-r6.2-p152`: straight struts with one bend piece. Complete, 148 results, 66 not in any other
  run, none with a new hull. `scripts/check.py` agrees on 147 and disputes 000038 (the same shape it disputes in `d2a2-c31`).
- `runs/webb4`: Webb's four piece types only, used as the sanity test.

## Window library

`windows/` holds a library of hull windows (convex unit-edged polygons such as the 12-gons of
Webb's toroid) with the solids that can frame them, built by `src/bin/windows.rs`. See
`windows/README.md`.

## Exact search

`src/bin/exact` is a second search for the same node-and-strut toroids, done in exact arithmetic
(`mise run exact -- --depth 3 --any 2 --links struts --max-radius 9 --out runs/x`). It takes the
same grammar flags as the main search (`--depth`, `--any`, `--links`, `--max-radius`,
`--max-pieces`, `--only`, `--seed-range`) and writes the same `results.tsv`, `results.jsonl` and
`off/`. `--list` prints every solid with its status and the joints it presents.

How it works:

- One fixed icosahedral frame: the 60 rotations with entries in Q(phi), and the "star" of 61
  lines (the 2-, 3- and 5-fold axes and the 30 images of (1, 1, 0)). Numbers live in
  K = Q(phi)(sqrt(phi + 2), sqrt 3, sqrt 2), degree 16 over Q (`field.rs`).
- A joint is a regular 3-, 4-, 5-, 6-, 8- or 10-gon with unit edges, every edge on a star line.
  There are 606 of them up to translation (`frame.rs`).
- A solid put on a joint is computed once, exactly: which of its other faces are joints again and
  where, and which of its own rotation axes are axis lines of the frame (`place.rs`). A chain is
  then a walk from joint to joint that adds exact translations; no rotation is multiplied along
  the way.
- A chain closes when the end piece's axis and the seed's axis are two frame lines that meet. That
  is one exact equation, linear in the translation, looked up by hash (`main.rs`, `ends`). The
  centre is exact, so the tests that depend only on the centre are cached per centre.
- A candidate is then checked by the same `validate` as the main search (floating point).

Scope. 52 of the 127 solids have a pose with every edge on the star. 44 more are exact as a
compound of those (for example the pentagonal antiprism, which in Webb's toroid is turned 36
degrees from the frame). The other 31 are outside this formulation and the exact search never
places them: the snub solids, the sphenocorona family, the square, hexagonal, octagonal and
decagonal antiprisms and the gyroelongated solids built on them. `--list` names them. A chain
whose joints are not among the 606 is also outside; all 682 recorded icosahedral results (217
distinct rows) are inside.

Measured on the 31-solid benchmark (`--depth 3 --any 2 --links struts --max-radius 9
--max-pieces 400`, 4 cores): both searches return the same 73 toroids; the main search takes 51
CPU-seconds, the exact search 102.

The `hull_faces` and `Q_edges` columns are not a function of the toroid: the same toroid reached
by a longer chain (more representative pieces) can list more hull faces and Q edges. On the
benchmark, toroid 9 of the main search comes out with 13, 15 or 22 hull-face entries depending on
the chain, while the vertex sets are congruent (same radii and same pairwise distances). The
dedupe signature does not use those columns and is right to merge them; a count of distinct hulls
keyed on `hull_faces` can count one hull more than once.
