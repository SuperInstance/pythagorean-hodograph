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
use num_traits::{One, Signed, ToPrimitive, Zero};

use crate::scalar::{Field, Real};

/// An exact rational number, kept in lowest terms with a positive
/// denominator. Construct from machine integers, from a decimal or
/// fraction string ([`core::str::FromStr`]), or via the `Field`
/// constructors; the fields are private so the invariant cannot be
/// broken from outside — including through serde, which (0.2) goes
/// through the same parser and re-normalises.
///
/// 0.2 (decision D3): no big-integer type appears in this type's public
/// API. Numerator and denominator are reported as decimal strings and
/// bit lengths, so the internal big-integer crate can change without a
/// breaking release.
#[derive(Clone, PartialEq, Eq, Hash)]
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
    /// `num / den`, reduced (crate-internal: big-integer parts).
    pub(crate) fn from_parts(num: BigInt, den: BigInt) -> Option<Self> {
        if den.is_zero() {
            return None;
        }
        let (mut n, mut d) = (num, den);
        if d.sign() == Sign::Minus {
            n = -n;
            d = -d;
        }
        if n.is_zero() {
            return Some(Rational {
                num: BigInt::zero(),
                den: BigInt::one(),
            });
        }
        let g = bgcd(&n, &d);
        Some(Rational {
            num: n / &g,
            den: d / &g,
        })
    }

    /// The integer `n` as a rational.
    pub fn int(n: i64) -> Self {
        Rational {
            num: BigInt::from(n),
            den: BigInt::one(),
        }
    }

    /// The integer `n` as a rational (128-bit input).
    pub fn from_i128(n: i128) -> Self {
        Rational {
            num: BigInt::from(n),
            den: BigInt::one(),
        }
    }

    /// `num / den` reduced to lowest terms; `None` iff `den == 0`.
    pub fn from_ratio_i128(num: i128, den: i128) -> Option<Self> {
        Self::from_parts(BigInt::from(num), BigInt::from(den))
    }

    /// The numerator in lowest terms as a decimal string, sign
    /// included (`"-3"` for −3/4).
    pub fn numerator_string(&self) -> alloc::string::String {
        alloc::format!("{}", self.num)
    }

    /// The denominator in lowest terms as a decimal string (always
    /// positive; `"1"` for integers).
    pub fn denominator_string(&self) -> alloc::string::String {
        alloc::format!("{}", self.den)
    }

    /// Bit length of |numerator| (0 for zero).
    pub fn numerator_bits(&self) -> u64 {
        self.num.bits()
    }

    /// Bit length of the denominator (1 for integers).
    pub fn denominator_bits(&self) -> u64 {
        self.den.bits()
    }

    /// True iff the denominator is 1.
    pub fn is_integer(&self) -> bool {
        self.den.is_one()
    }

    /// −1, 0 or 1.
    pub fn signum(&self) -> i8 {
        match self.num.sign() {
            Sign::Minus => -1,
            Sign::NoSign => 0,
            Sign::Plus => 1,
        }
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
        Rational::from_parts(BigInt::from(rn), BigInt::from(rd))
    }

    /// Bit length of the larger of numerator and denominator — the
    /// number exact-path budgets are expressed in.
    pub fn coefficient_bits(&self) -> u64 {
        core::cmp::max(self.num.bits(), self.den.bits())
    }

    /// The nearest `f64`, correctly rounded (round to nearest, ties to
    /// even), for every rational: no NaN, `±∞` only when the value is
    /// beyond `f64::MAX` after rounding, subnormals and signed zero
    /// handled (spec §7.2). 0.1 truncated to 53 bits and returned NaN
    /// when both parts exceeded ~1077 bits.
    pub fn to_f64(&self) -> f64 {
        if self.num.is_zero() {
            return 0.0;
        }
        let neg = self.num.sign() == Sign::Minus;
        let n = self.num.magnitude().clone();
        let d = self.den.magnitude().clone();
        // Shift k so 2^k · |n| / d lies in [2^54, 2^56): the integer
        // quotient then carries 55 or 56 significant bits, enough for
        // a 53-bit significand plus a round bit.
        let t = n.bits() as i64 - d.bits() as i64;
        let mut k: i64 = 55 - t;
        let q_int: BigUint;
        let rem: BigUint;
        loop {
            let (num_s, den_s) = if k >= 0 {
                (n.clone() << (k as usize), d.clone())
            } else {
                (n.clone(), d.clone() << ((-k) as usize))
            };
            let q = &num_s / &den_s;
            let r = &num_s % &den_s;
            let bl = q.bits();
            if bl > 56 {
                k -= 1;
                continue;
            }
            if bl < 55 {
                k += 1;
                continue;
            }
            q_int = q;
            rem = r;
            break;
        }
        let sticky = !rem.is_zero();
        let l = q_int.bits() as i64; // 55 or 56
        let e0 = l - 1 - k;
        let sign_bit: u64 = if neg { 1u64 << 63 } else { 0 };

        if e0 < -1022 {
            // Subnormal: round once at the subnormal grid, value / 2^-1074.
            let sh = (k - 1074) as usize;
            let denom_shift = BigUint::one() << sh;
            let low = q_int.clone() % &denom_shift;
            let base = q_int.clone() >> sh;
            let half = BigUint::one() << (sh - 1);
            let base_odd = (base.clone() & BigUint::one()) == BigUint::one();
            let round_up = low > half || (low == half && (sticky || base_odd));
            let r = if round_up {
                base + BigUint::one()
            } else {
                base
            };
            if r.is_zero() {
                return f64::from_bits(sign_bit);
            }
            let two52 = BigUint::one() << 52usize;
            if r >= two52 {
                // Rounded up to the smallest normal.
                return f64::from_bits(sign_bit | (1u64 << 52));
            }
            let mant = r.to_u64().unwrap_or(0);
            return f64::from_bits(sign_bit | mant);
        }

        // Normal: round the 55/56-bit quotient to 53 bits (ties to even,
        // sticky breaking ties), handle a carry, then place the exponent.
        let s_shift = (l - 53) as usize; // 2 or 3
        let low_mask = (1u64 << s_shift) - 1;
        let q_u = q_int.to_u64().unwrap_or(0);
        let low = q_u & low_mask;
        let mut base = q_u >> s_shift;
        let half = 1u64 << (s_shift - 1);
        let round_up = low > half || (low == half && (sticky || (base & 1) == 1));
        if round_up {
            base += 1;
        }
        let mut e = (s_shift as i64) - k + 52;
        if base >= (1u64 << 53) {
            base >>= 1;
            e += 1;
        }
        if e > 1023 {
            return f64::from_bits(sign_bit | 0x7ff0_0000_0000_0000);
        }
        if e < -1022 {
            return f64::from_bits(sign_bit);
        }
        let exp_bits = ((e + 1023) as u64) << 52;
        let mant = base - (1u64 << 52);
        f64::from_bits(sign_bit | exp_bits | mant)
    }
}

/// Why a string did not parse as a [`Rational`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParseRationalError {
    kind: &'static str,
}

impl ParseRationalError {
    /// A short description of what was wrong.
    pub fn kind(&self) -> &'static str {
        self.kind
    }
}

impl fmt::Display for ParseRationalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "invalid rational: {}", self.kind)
    }
}

#[cfg(feature = "std")]
impl std::error::Error for ParseRationalError {}

#[cfg(not(feature = "std"))]
impl core::error::Error for ParseRationalError {}

fn parse_uint_digits(s: &str) -> Option<BigUint> {
    if s.is_empty() {
        return None;
    }
    let mut n = BigUint::zero();
    for ch in s.bytes() {
        if !ch.is_ascii_digit() {
            return None;
        }
        n = n * 10u32 + BigUint::from((ch - b'0') as u32);
    }
    Some(n)
}

fn signed_bigint(mag: BigUint, neg: bool) -> BigInt {
    if mag.is_zero() {
        BigInt::zero()
    } else if neg {
        BigInt::from_biguint(Sign::Minus, mag)
    } else {
        BigInt::from_biguint(Sign::Plus, mag)
    }
}

impl core::str::FromStr for Rational {
    type Err = ParseRationalError;
    /// Accepts, with optional leading `+`/`-` and no whitespace:
    /// integers (`"42"`), fractions (`"-6/8"` → −3/4; the denominator
    /// is an unsigned non-zero integer), and decimals with an optional
    /// exponent (`"1.25"`, `".5"`, `"2."`, `"1.5e-2"`, `"3E4"`), all
    /// converted exactly. Rejects empty strings, `"1/0"`, `"1/-2"`,
    /// `"1.2/3"`, `"inf"`, `"nan"`, interior spaces (spec §7.1).
    fn from_str(s: &str) -> core::result::Result<Self, Self::Err> {
        let err = |kind: &'static str| ParseRationalError { kind };
        let bytes = s.as_bytes();
        if bytes.is_empty() {
            return Err(err("empty"));
        }
        let mut i = 0usize;
        let mut neg = false;
        match bytes[0] {
            b'+' => i = 1,
            b'-' => {
                neg = true;
                i = 1;
            }
            _ => {}
        }
        if i >= bytes.len() {
            return Err(err("no digits"));
        }
        let int_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let int_digits = &s[int_start..i];

        if i < bytes.len() && bytes[i] == b'/' {
            // Fraction: integer / unsigned digits.
            if int_digits.is_empty() {
                return Err(err("missing numerator"));
            }
            let rest = &s[i + 1..];
            if rest.is_empty() || !rest.bytes().all(|c| c.is_ascii_digit()) {
                return Err(err("bad denominator"));
            }
            let num = parse_uint_digits(int_digits).ok_or_else(|| err("bad numerator"))?;
            let den = parse_uint_digits(rest).ok_or_else(|| err("bad denominator"))?;
            if den.is_zero() {
                return Err(err("zero denominator"));
            }
            return Rational::from_parts(
                signed_bigint(num, neg),
                BigInt::from_biguint(Sign::Plus, den),
            )
            .ok_or_else(|| err("zero denominator"));
        }

        // Decimal / integer with optional exponent.
        let mut frac_digits: &str = "";
        if i < bytes.len() && bytes[i] == b'.' {
            i += 1;
            let fs = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            frac_digits = &s[fs..i];
        }
        if int_digits.is_empty() && frac_digits.is_empty() {
            return Err(err("no digits"));
        }
        let mut exp: i64 = 0;
        if i < bytes.len() && (bytes[i] == b'e' || bytes[i] == b'E') {
            i += 1;
            let mut eneg = false;
            if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
                eneg = bytes[i] == b'-';
                i += 1;
            }
            let es = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            if i == es {
                return Err(err("missing exponent digits"));
            }
            for ch in s[es..i].bytes() {
                let d = (ch - b'0') as i64;
                exp = exp
                    .checked_mul(10)
                    .and_then(|v| v.checked_add(d))
                    .ok_or_else(|| err("exponent overflow"))?;
            }
            if eneg {
                exp = -exp;
            }
        }
        if i != bytes.len() {
            return Err(err("unexpected characters"));
        }

        let mut mant = BigUint::zero();
        for ch in int_digits.bytes().chain(frac_digits.bytes()) {
            mant = mant * 10u32 + BigUint::from((ch - b'0') as u32);
        }
        let frac_len = frac_digits.len() as i64;
        let shift = exp
            .checked_sub(frac_len)
            .ok_or_else(|| err("exponent overflow"))?;
        let (mut num, mut den) = (mant, BigUint::one());
        if shift >= 0 {
            num = num * BigUint::from(10u32).pow(shift as u32);
        } else {
            den = BigUint::from(10u32).pow((-shift) as u32);
        }
        Rational::from_parts(
            signed_bigint(num, neg),
            BigInt::from_biguint(Sign::Plus, den),
        )
        .ok_or_else(|| err("zero denominator"))
    }
}

impl From<i64> for Rational {
    fn from(n: i64) -> Self {
        Rational::int(n)
    }
}

impl From<i32> for Rational {
    fn from(n: i32) -> Self {
        Rational::int(n as i64)
    }
}

impl From<i128> for Rational {
    fn from(n: i128) -> Self {
        Rational::from_i128(n)
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for Rational {
    /// Serialises as the string `"n/d"` (or `"n"` for integers) — the
    /// [`Display`](fmt::Display) form, independent of the big-integer
    /// crate.
    fn serialize<Se: serde::Serializer>(
        &self,
        serializer: Se,
    ) -> core::result::Result<Se::Ok, Se::Error> {
        serializer.collect_str(self)
    }
}

#[cfg(feature = "serde")]
impl<'de> serde::Deserialize<'de> for Rational {
    /// Parses with [`FromStr`](core::str::FromStr), so the lowest-terms,
    /// positive-denominator invariant always holds; `"1/0"` and other
    /// malformed strings are errors.
    fn deserialize<D: serde::Deserializer<'de>>(
        deserializer: D,
    ) -> core::result::Result<Self, D::Error> {
        let s = <alloc::string::String as serde::Deserialize>::deserialize(deserializer)?;
        core::str::FromStr::from_str(&s).map_err(serde::de::Error::custom)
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
        Rational {
            num: BigInt::zero(),
            den: BigInt::one(),
        }
    }
    fn one() -> Self {
        Rational {
            num: BigInt::one(),
            den: BigInt::one(),
        }
    }
    fn from_i64(n: i64) -> Self {
        Rational::int(n)
    }
    fn from_ratio(num: i64, den: i64) -> Self {
        Rational::from_parts(BigInt::from(num), BigInt::from(den))
            .expect("from_ratio with zero denominator")
    }
}

impl Real for Rational {
    fn abs(self) -> Self {
        Rational {
            num: self.num.abs(),
            den: self.den,
        }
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
        Rational::from_parts(num, den).expect("denominator product is non-zero")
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
        Rational {
            num: -self.num,
            den: self.den,
        }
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
            Rational {
                num: -o.den.clone(),
                den: -o.num,
            }
        } else {
            Rational {
                num: o.den,
                den: o.num,
            }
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
        let big = Rational::from_parts(BigInt::from(1u64) << 70usize, BigInt::from(3u64).pow(40))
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
