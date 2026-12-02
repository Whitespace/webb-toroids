//! Exact arithmetic in K = Q(phi)(r, t, w) with phi^2 = phi + 1, r^2 = phi + 2, t^2 = 3, w^2 = 2.
//!
//! K has degree 16 over Q. Basis element i is phi^(i & 1) times the product of the generators
//! whose bit is set in i >> 1 (bit 0: r, bit 1: t, bit 2: w). An element is 16 integer numerators
//! over one positive denominator, kept in lowest terms, so equal numbers have equal
//! representations and `==`, `Hash` and `Ord` are exact (`Ord` is an arbitrary total order, not
//! the order of the real numbers).
//!
//! Why this field: the unit vectors along the 2-, 3- and 5-fold axes of the icosahedral group and
//! along the 30 "green" lines (the images of (1, 1, 0)) have coordinates in Q(phi), Q(phi) / r,
//! Q(phi) / t and Q(phi) / w, and the sines and cosines of the turns of a regular 3-, 4-, 5-, 6-,
//! 8- and 10-gon are in K.
use std::sync::OnceLock;

pub const N: usize = 16;

#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Debug)]
pub struct K {
    pub n: [i64; N],
    pub d: i64,
}

struct Tab {
    /// basis[i] * basis[j] = c0 * basis[b] + c1 * basis[b + 1]
    m: [[(usize, i64, i64); N]; N],
    val: [f64; N],
}

fn tab() -> &'static Tab {
    static T: OnceLock<Tab> = OnceLock::new();
    T.get_or_init(|| {
        let zmul = |a: (i64, i64), b: (i64, i64)| (a.0 * b.0 + a.1 * b.1, a.0 * b.1 + a.1 * b.0 + a.1 * b.1);
        let phi = (1.0 + 5f64.sqrt()) / 2.0;
        let gen = [(phi + 2.0).sqrt(), 3f64.sqrt(), 2f64.sqrt()];
        let sq = [(2i64, 1i64), (3, 0), (2, 0)];
        let mut m = [[(0usize, 0i64, 0i64); N]; N];
        let mut val = [0.0; N];
        for i in 0..N {
            let mut x = if i & 1 == 1 { phi } else { 1.0 };
            for b in 0..3 { if (i >> 1) >> b & 1 == 1 { x *= gen[b]; } }
            val[i] = x;
            for j in 0..N {
                let (mi, mj) = (i >> 1, j >> 1);
                let mut f = (1i64, 0i64);
                for b in 0..3 { if (mi & mj) >> b & 1 == 1 { f = zmul(f, sq[b]); } }
                if i & 1 == 1 { f = zmul(f, (0, 1)); }
                if j & 1 == 1 { f = zmul(f, (0, 1)); }
                m[i][j] = ((mi ^ mj) << 1, f.0, f.1);
            }
        }
        Tab { m, val }
    })
}

/// the real values of the 16 basis elements
pub fn basis_values() -> &'static [f64; N] { &tab().val }

fn gcd(mut a: u128, mut b: u128) -> u128 {
    if a <= u64::MAX as u128 && b <= u64::MAX as u128 {
        let (mut x, mut y) = (a as u64, b as u64);
        while y != 0 { let t = x % y; x = y; y = t; }
        return x as u128;
    }
    while b != 0 { let t = a % b; a = b; b = t; }
    a
}

impl K {
    pub const ZERO: K = K { n: [0; N], d: 1 };
    pub const ONE: K = K { n: [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], d: 1 };

    pub fn int(a: i64) -> K { K::zphi(a, 0) }
    /// a + b phi
    pub fn zphi(a: i64, b: i64) -> K { let mut k = K::ZERO; k.n[0] = a; k.n[1] = b; k }
    /// (a + b phi) / d
    pub fn qphi(a: i64, b: i64, d: i64) -> K { K::zphi(a, b).div_int(d) }
    /// the generators r = sqrt(phi + 2), t = sqrt 3, w = sqrt 2
    pub fn r() -> K { let mut k = K::ZERO; k.n[2] = 1; k }
    pub fn t() -> K { let mut k = K::ZERO; k.n[4] = 1; k }
    pub fn w() -> K { let mut k = K::ZERO; k.n[8] = 1; k }

    fn norm(n: [i128; N], d: i128) -> K {
        assert!(d != 0, "division by zero in K");
        let mut g = d.unsigned_abs();
        if g != 1 {
            for x in n.iter() {
                if *x != 0 { g = gcd(g, x.unsigned_abs()); if g == 1 { break; } }
            }
        }
        let s: i128 = if d < 0 { -(g as i128) } else { g as i128 };
        let mut o = K::ZERO;
        for i in 0..N { o.n[i] = i64::try_from(n[i] / s).expect("numerator overflow in K"); }
        o.d = i64::try_from(d / s).expect("denominator overflow in K");
        o
    }

    pub fn is_zero(&self) -> bool { self.n.iter().all(|x| *x == 0) }
    pub fn neg(&self) -> K { let mut o = *self; for x in o.n.iter_mut() { *x = -*x; } o }
    pub fn add(&self, b: &K) -> K {
        let mut n = [0i128; N];
        if self.d == b.d {
            for i in 0..N { n[i] = self.n[i] as i128 + b.n[i] as i128; }
            return K::norm(n, self.d as i128);
        }
        for i in 0..N { n[i] = self.n[i] as i128 * b.d as i128 + b.n[i] as i128 * self.d as i128; }
        K::norm(n, self.d as i128 * b.d as i128)
    }
    pub fn sub(&self, b: &K) -> K { self.add(&b.neg()) }
    pub fn mul(&self, b: &K) -> K {
        let t = tab();
        let mut n = [0i128; N];
        for i in 0..N {
            let x = self.n[i] as i128;
            if x == 0 { continue; }
            for j in 0..N {
                let y = b.n[j] as i128;
                if y == 0 { continue; }
                let (k, c0, c1) = t.m[i][j];
                let p = x * y;
                n[k] += p * c0 as i128;
                n[k + 1] += p * c1 as i128;
            }
        }
        K::norm(n, self.d as i128 * b.d as i128)
    }
    pub fn mul_int(&self, a: i64) -> K {
        let mut n = [0i128; N];
        for i in 0..N { n[i] = self.n[i] as i128 * a as i128; }
        K::norm(n, self.d as i128)
    }
    pub fn div_int(&self, a: i64) -> K {
        let mut n = [0i128; N];
        for i in 0..N { n[i] = self.n[i] as i128; }
        K::norm(n, self.d as i128 * a as i128)
    }
    /// the automorphism that changes the sign of generator `bit` (0: r, 1: t, 2: w)
    fn conj(&self, bit: usize) -> K {
        let mut o = *self;
        for i in 0..N { if (i >> 1) >> bit & 1 == 1 { o.n[i] = -o.n[i]; } }
        o
    }
    pub fn inv(&self) -> K {
        assert!(!self.is_zero(), "inverse of zero in K");
        // x * conj(x) lies in the subfield without that generator; peel the three off in turn
        let mut num = K::ONE;
        let mut x = *self;
        for bit in 0..3 {
            if (0..N).any(|i| (i >> 1) >> bit & 1 == 1 && x.n[i] != 0) {
                let c = x.conj(bit);
                num = num.mul(&c);
                x = x.mul(&c);
            }
        }
        assert!(x.n[2..].iter().all(|v| *v == 0));
        // x = (a + b phi) / d; the conjugate of phi is 1 - phi, the norm a^2 + ab - b^2
        let (a, b, d) = (x.n[0] as i128, x.n[1] as i128, x.d as i128);
        let nm = a * a + a * b - b * b;
        let mut n = [0i128; N];
        n[0] = (a + b) * d;
        n[1] = -b * d;
        num.mul(&K::norm(n, nm))
    }
    pub fn to_f64(&self) -> f64 {
        let t = tab();
        let mut s = 0.0;
        for i in 0..N { if self.n[i] != 0 { s += self.n[i] as f64 * t.val[i]; } }
        s / self.d as f64
    }
}

pub type V3K = [K; 3];
pub type M3K = [[K; 3]; 3];

pub const VZERO: V3K = [K::ZERO; 3];

pub fn vadd(a: &V3K, b: &V3K) -> V3K { [a[0].add(&b[0]), a[1].add(&b[1]), a[2].add(&b[2])] }
pub fn vsub(a: &V3K, b: &V3K) -> V3K { [a[0].sub(&b[0]), a[1].sub(&b[1]), a[2].sub(&b[2])] }
pub fn vneg(a: &V3K) -> V3K { [a[0].neg(), a[1].neg(), a[2].neg()] }
pub fn vscale(a: &V3K, s: &K) -> V3K { [a[0].mul(s), a[1].mul(s), a[2].mul(s)] }
pub fn vdot(a: &V3K, b: &V3K) -> K { a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2])) }
pub fn vcross(a: &V3K, b: &V3K) -> V3K {
    [a[1].mul(&b[2]).sub(&a[2].mul(&b[1])), a[2].mul(&b[0]).sub(&a[0].mul(&b[2])), a[0].mul(&b[1]).sub(&a[1].mul(&b[0]))]
}
pub fn vf(a: &V3K) -> [f64; 3] { [a[0].to_f64(), a[1].to_f64(), a[2].to_f64()] }
pub fn mvk(m: &M3K, v: &V3K) -> V3K { [vdot(&m[0], v), vdot(&m[1], v), vdot(&m[2], v)] }
pub fn mtk(m: &M3K) -> M3K {
    [[m[0][0], m[1][0], m[2][0]], [m[0][1], m[1][1], m[2][1]], [m[0][2], m[1][2], m[2][2]]]
}
pub fn mmulk(a: &M3K, b: &M3K) -> M3K {
    let bt = mtk(b);
    let mut o = [[K::ZERO; 3]; 3];
    for i in 0..3 { for j in 0..3 { o[i][j] = vdot(&a[i], &bt[j]); } }
    o
}
pub fn mf(m: &M3K) -> [[f64; 3]; 3] { [vf(&m[0]), vf(&m[1]), vf(&m[2])] }
pub const MIDENT: M3K = [[K::ONE, K::ZERO, K::ZERO], [K::ZERO, K::ONE, K::ZERO], [K::ZERO, K::ZERO, K::ONE]];
/// sum of outer products: columns (a1, a2, a3) times rows (b1, b2, b3), i.e. the matrix taking
/// the orthonormal frame b to the orthonormal frame a
pub fn frame_map(a: &[V3K; 3], b: &[V3K; 3]) -> M3K {
    let mut o = [[K::ZERO; 3]; 3];
    for i in 0..3 { for j in 0..3 {
        o[i][j] = a[0][i].mul(&b[0][j]).add(&a[1][i].mul(&b[1][j])).add(&a[2][i].mul(&b[2][j]));
    } }
    o
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn field() {
        let phi = K::zphi(0, 1);
        assert_eq!(phi.mul(&phi), K::zphi(1, 1));
        assert_eq!(K::r().mul(&K::r()), K::zphi(2, 1));
        assert_eq!(K::t().mul(&K::t()), K::int(3));
        assert_eq!(K::w().mul(&K::w()), K::int(2));
        // numerators are i64 and overflow panics, so the elements here are the size the search meets
        let xs = [
            K::zphi(3, -2).add(&K::r().mul(&K::qphi(1, 4, 7))),
            K::zphi(1, 1).add(&K::t().mul(&K::w())),
            K::r().add(&K::t()).add(&K::w()),
            K::qphi(2, 1, 3).add(&K::w().mul(&K::r())),
        ];
        for x in xs {
            assert_eq!(x.mul(&x.inv()), K::ONE);
            assert!((x.to_f64() * x.inv().to_f64() - 1.0).abs() < 1e-9);
        }
    }
}
