//! Congruent seeds. The seed list names every rotation axis of a solid and, under each, every
//! face up to the rotations that keep that axis line. A rotation g of the solid that carries
//! (axis line a, face f) onto (a', f') carries the whole search from (a, f) onto the search from
//! (a', f'): the same chains and the same toroids, turned by g. Nothing the search tests or
//! records about a toroid depends on how it lies in space, so one seed of each such class finds
//! every toroid the others would.
use crate::geom::*;
use crate::solids::Solid;

/// For every seed (solid, axis, exit face) of the list, the index of the first seed of its class:
/// the least (axis, face) that a rotation of the solid carries it onto. The list must be in the
/// order `main` builds it (by solid, axis, face).
///
/// The image of an axis is matched as a line: `axes` holds one direction per line, a rotation
/// may give the opposite one, and the search does not depend on which of the two it is handed
/// (the list's own face representatives already rely on that). The least pair has the least axis
/// of the orbit, so the seeds that are first in their class are exactly those on the first axis
/// of each orbit of axes, with all the faces the list gives that axis.
pub fn first_of_class(lib: &[Solid], seeds: &[(usize, usize, usize)]) -> Vec<usize> {
    seeds.iter().map(|&(si, ai, f)| {
        let s = &lib[si];
        let u = s.axes[ai].0;
        let mut best = (ai, f);
        for (k, m) in s.syms.iter().enumerate() {
            let v = mv(m, u);
            let aj = s.axes.iter().position(|a| dot(a.0, v).abs() > 1.0 - 1e-9).expect("a rotation of the solid takes an axis to no axis");
            best = best.min((aj, s.fperm[k][f]));
        }
        // the least face over the rotations onto that axis is a face representative of it
        seeds.binary_search(&(si, best.0, best.1)).expect("the first seed of a class is not in the seed list")
    }).collect()
}
