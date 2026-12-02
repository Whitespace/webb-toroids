//! Fixed-denominator integer forms for the search loop.
//!
//! Every position the search adds up is a vector over K whose denominators divide `L`, so it is
//! stored as L times itself: 3 x 16 integers. A linear form with coefficients in Q(phi) is stored
//! as integers too, and applying one is 96 integer multiplications with no reduction. Two exact
//! numbers of the same kind are equal exactly when their integer arrays are equal.
use crate::field::*;

pub type ZK = [i64; N];
pub type ZV = [ZK; 3];
pub type ZV32 = [[i32; N]; 3];
/// a vector of Q(phi)^3 times a fixed integer: [a, b] is a + b phi
pub type Q3 = [[i64; 2]; 3];

/// common denominator of positions: 2^4 3^2 5^2
pub const L: i64 = 3600;

pub fn zk(k: &K, l: i64) -> ZK {
    assert!(l % k.d == 0, "denominator {} does not divide {}", k.d, l);
    let f = l / k.d;
    let mut o = [0i64; N];
    for i in 0..N { o[i] = k.n[i] * f; }
    o
}
pub fn zv(v: &V3K) -> ZV { [zk(&v[0], L), zk(&v[1], L), zk(&v[2], L)] }
pub fn zv32(v: &V3K) -> ZV32 {
    let z = zv(v);
    let mut o = [[0i32; N]; 3];
    for c in 0..3 { for i in 0..N { o[c][i] = i32::try_from(z[c][i]).expect("offset too large"); } }
    o
}
pub fn q3(v: &V3K, l: i64) -> Q3 {
    let mut o = [[0i64; 2]; 3];
    for c in 0..3 {
        let z = zk(&v[c], l);
        assert!(z[2..].iter().all(|x| *x == 0), "not a vector over Q(phi)");
        o[c] = [z[0], z[1]];
    }
    o
}
/// least l with l * v integral
pub fn den(v: &V3K) -> i64 {
    let g = |a: i64, b: i64| { let (mut a, mut b) = (a, b); while b != 0 { let t = a % b; a = b; b = t; } a };
    let mut l = 1;
    for c in 0..3 { l = l / g(l, v[c].d) * v[c].d; }
    l
}
#[inline]
pub fn zdot(d: &ZV, m: &Q3) -> ZK {
    let mut o = [0i64; N];
    for c in 0..3 {
        let (a, b) = (m[c][0], m[c][1]);
        if a == 0 && b == 0 { continue; }
        for k in 0..N / 2 {
            let (x0, x1) = (d[c][2 * k], d[c][2 * k + 1]);
            o[2 * k] += x0 * a + x1 * b;
            o[2 * k + 1] += x0 * b + x1 * a + x1 * b;
        }
    }
    o
}
#[inline]
pub fn zadd(d: &ZV, e: &ZV32) -> ZV {
    let mut o = *d;
    for c in 0..3 { for i in 0..N { o[c][i] += e[c][i] as i64; } }
    o
}
#[inline]
pub fn zneg(a: &ZK) -> ZK { let mut o = *a; for x in o.iter_mut() { *x = -*x; } o }
#[inline]
pub fn zsum(a: &ZK, b: &ZK) -> ZK { let mut o = *a; for i in 0..N { o[i] += b[i]; } o }
#[inline]
pub fn zhash(tag: u64, a: &ZK) -> u64 {
    let mut h = tag.wrapping_mul(0x9E3779B97F4A7C15);
    for x in a { h = (h.rotate_left(5) ^ *x as u64).wrapping_mul(0x517CC1B727220A95); }
    h ^ (h >> 32)
}
pub fn zf(a: &ZK, den: f64) -> f64 {
    let v = basis_values();
    let mut s = 0.0;
    for i in 0..N { if a[i] != 0 { s += a[i] as f64 * v[i]; } }
    s / den
}
