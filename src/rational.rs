//! `Rational`: exact rational arithmetic over arbitrary-precision
//! integers (feature `exact`).
//!
//! This is the certifying scalar. It implements [`Field`] and
//! [`Real`] and deliberately **not** [`Float`](crate::Float): any
//! code path that would need a square root of a non-square simply
//! does not compile over `Rational`, which is how the crate keeps
//! its exactness claims honest (DECISIONS D1).
//!
//! Patterns adopted from the fleet's seed parts after inspection
//! (DECISIONS D3): cross-cancel before multiplying (keeps bit growth
//! down), and *fail* on overflow-adjacent conditions instead of
//! drifting — here, arbitrary precision removes the fixed-width bound,
//! and the exact paths carry explicit bit budgets instead
//! ([`Error::BudgetExceeded`](crate::Error::BudgetExceeded)).
//!
//! # Panics
//!
//! The arithmetic operators follow the primitive-integer contract:
//! division by a zero `Rational` panics. Public constructors in this
//! crate check their inputs and return typed errors before any such
//! division can be reached from user data.

use core::cmp::Ordering;
use core::fmt;
use core::ops::{Add, Div, Mul, Neg, Sub};

use num_bigint::{BigInt, BigUint, Sign};
use num_integer::Integer;
use num_traits::{One, Signed, Zero};

use crate::scalar::{Field, Real};

/// An exact rational number, kept in lowest terms with a positive
/// denominator. Construct via [`Rational::new`] or the `Field`
/// constructors; the fields are private so the invariant cannot be
/// broken from outside.
#[derive(Clone, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Rational {
    num: BigInt,
    den: BigInt, // invariant: den > 0, gcd(|num|, den) = 1
}

fn bgcd(a: &BigInt, b: &BigInt) -> BigInt {
    a.gcd(b)
}

/// Integer square root of a non-negative `BigUint`: the largest
/// `r` with `r * r <= n`. Newton's method on integers.
pub(crate) fn isqrt(n: &BigUint) -> BigUint {
    if n.is_zero() {
        return BigUint::zero();
    }
    // Initial guess: 2^ceil(bits/2) >= sqrt(n).
    let bits = n.bits();
    let mut x = BigUint::one() << ((bits.div_ceil(2)) as usize);
    loop {
        let y = (&x + n / &x) >> 1usize;
        if y >= x {
            return x;
        }
        x = y;
    }
}

/// True iff `n` is a perfect square in ℤ (and if so, its root).
pub(crate) fn perfect_square(n: &BigUint) -> Option<BigUint> {
    let r = isqrt(n);
    if &r * &r == *n {
        Some(r)
    } else {
        None
    }
}

impl Rational {
    /// `num / den`, reduced. Returns `None` iff `den == 0`.
    pub fn new(num: BigInt, den: BigInt) -> Option<Self> {
        if den.is_zero() {
            return None;
        }
        let (mut n, mut d) = (num, den);
        if d.sign() == Sign::Minus {
            n = -n;
            d = -d;
        }
        if n.is_zero() {
            return Some(Rational { num: BigInt::zero(), den: BigInt::one() });
        }
        let g = bgcd(&n, &d);
        Some(Rational { num: n / &g, den: d / &g })
    }

    /// The integer `n` as a rational.
    pub fn int(n: i64) -> Self {
        Rational { num: BigInt::from(n), den: BigInt::one() }
    }

    /// Numerator (carries the sign).
    pub fn numerator(&self) -> &BigInt {
        &self.num
    }

    /// Denominator (always positive).
    pub fn denominator(&self) -> &BigInt {
        &self.den
    }

    /// True iff this rational is a perfect square in ℚ.
    pub fn is_square(&self) -> bool {
        self.sqrt_exact().is_some()
    }

    /// The exact square root if this rational is a square in ℚ
    /// (numerator and denominator both perfect squares, value ≥ 0);
    /// `None` otherwise. This is the *only* square-root-like
    /// operation on `Rational`, and it is partial by design.
    pub fn sqrt_exact(&self) -> Option<Self> {
        if self.num.sign() == Sign::Minus {
            return None;
        }
        let rn = perfect_square(self.num.magnitude())?;
        let rd = perfect_square(self.den.magnitude())?;
        Rational::new(BigInt::from(rn), BigInt::from(rd))
    }

    /// Bit length of the larger of numerator and denominator — the
    /// number exact-path budgets are expressed in.
    pub fn coefficient_bits(&self) -> u64 {
        core::cmp::max(self.num.bits(), self.den.bits())
    }

    /// Nearest f64 (for display and for seeding float computations;
    /// never used inside an exact path).
    pub fn to_f64(&self) -> f64 {
        // BigInt -> f64 via the top 53 bits; adequate for display.
        fn bi_to_f64(x: &BigInt) -> f64 {
            if x.is_zero() {
                return 0.0;
            }
            let neg = x.sign() == Sign::Minus;
            let m = x.magnitude();
            let bits = m.bits();
            let v = if bits <= 128 {
                let mut val: u128 = 0;
                let mut shift = 0u32;
                for limb in m.iter_u32_digits() {
                    if shift >= 128 { break; }
                    val |= (limb as u128) << shift;
                    shift += 32;
                }
                val as f64
            } else {
                let shift = (bits - 53) as usize;
                let top = m >> shift;
                let mut val: u64 = 0;
                let mut s = 0u32;
                for limb in top.iter_u32_digits() {
                    if s >= 64 { break; }
                    val |= (limb as u64) << s;
                    s += 32;
                }
                (val as f64) * libm_free_pow2(shift as i32)
            };
            if neg { -v } else { v }
        }
        fn libm_free_pow2(e: i32) -> f64 {
            // 2^e by repeated squaring on exact powers of two.
            let mut r = 1.0f64;
            let mut base = 2.0f64;
            let mut e = e;
            if e < 0 {
                base = 0.5;
                e = -e;
            }
            let mut k = e;
            while k > 0 {
                if k & 1 == 1 { r *= base; }
                base *= base;
                k >>= 1;
            }
            r
        }
        bi_to_f64(&self.num) / bi_to_f64(&self.den)
    }
}

impl fmt::Display for Rational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.den.is_one() {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

impl fmt::Debug for Rational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Rational({})", self)
    }
}

impl Field for Rational {
    fn zero() -> Self {
        Rational { num: BigInt::zero(), den: BigInt::one() }
    }
    fn one() -> Self {
        Rational { num: BigInt::one(), den: BigInt::one() }
    }
    fn from_i64(n: i64) -> Self {
        Rational::int(n)
    }
    fn from_ratio(num: i64, den: i64) -> Self {
        Rational::new(BigInt::from(num), BigInt::from(den)).expect("from_ratio with zero denominator")
    }
}

impl Real for Rational {
    fn abs(self) -> Self {
        Rational { num: self.num.abs(), den: self.den }
    }
}

impl PartialOrd for Rational {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Rational {
    fn cmp(&self, other: &Self) -> Ordering {
        // Denominators are positive: cross-multiply and compare.
        let l = &self.num * &other.den;
        let r = &other.num * &self.den;
        l.cmp(&r)
    }
}

impl Add for Rational {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        // Add over the lcm of the denominators to slow bit growth.
        let g = bgcd(&self.den, &o.den);
        let l = &self.den / &g;
        let r = &o.den / &g;
        let num = &self.num * &r + &o.num * &l;
        let den = &self.den * &r;
        Rational::new(num, den).expect("denominator product is non-zero")
    }
}

impl Sub for Rational {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        self + (-o)
    }
}

impl Neg for Rational {
    type Output = Self;
    fn neg(self) -> Self {
        Rational { num: -self.num, den: self.den }
    }
}

impl Mul for Rational {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        // Cross-cancel first (the seed-crate pattern, DECISIONS D3):
        // this is what keeps exact chains alive.
        let g1 = bgcd(&self.num, &o.den);
        let g2 = bgcd(&o.num, &self.den);
        let num = (&self.num / &g1) * (&o.num / &g2);
        let den = (&self.den / &g2) * (&o.den / &g1);
        Rational { num, den }
    }
}

impl Div for Rational {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        assert!(!o.num.is_zero(), "Rational division by zero");
        let recip = if o.num.sign() == Sign::Minus {
            Rational { num: -o.den.clone(), den: -o.num }
        } else {
            Rational { num: o.den, den: o.num }
        };
        // recip is already in lowest terms (o was).
        self * recip
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r(n: i64, d: i64) -> Rational {
        Rational::from_ratio(n, d)
    }

    #[test]
    fn arithmetic_is_exact() {
        assert_eq!(r(1, 3) + r(1, 6), r(1, 2));
        assert_eq!(r(2, 3) * r(9, 4), r(3, 2));
        assert_eq!(r(1, 2) / r(3, 4), r(2, 3));
        assert_eq!(-r(3, 5), r(-3, 5));
        assert!(r(355, 113) < r(22, 7));
        assert_eq!(r(4, 6), r(2, 3)); // reduced on construction
    }

    #[test]
    fn square_tests() {
        assert_eq!(r(4, 9).sqrt_exact(), Some(r(2, 3)));
        assert_eq!(r(2, 1).sqrt_exact(), None);
        assert_eq!(r(-1, 4).sqrt_exact(), None);
        assert_eq!(r(0, 1).sqrt_exact(), Some(r(0, 1)));
        // A large square: (2^70 / 3^40)^2 built from parts.
        let big = Rational::new(
            BigInt::from(1u64) << 70usize,
            BigInt::from(3u64).pow(40),
        )
        .unwrap();
        let sq = big.clone() * big.clone();
        assert_eq!(sq.sqrt_exact(), Some(big));
    }

    #[test]
    fn isqrt_correct() {
        for n in [0u64, 1, 2, 3, 4, 15, 16, 17, 10_000] {
            let bi = BigUint::from(n);
            let root = isqrt(&bi);
            assert!(root.clone() * root.clone() <= bi);
            let up = &root + 1u32;
            assert!(up.clone() * up > bi);
        }
        let big = (BigUint::from(1u64) << 200usize) + BigUint::from(12345u64);
        let root = isqrt(&big);
        assert_eq!(root, BigUint::from(1u64) << 100usize);
    }
}
