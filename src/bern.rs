//! TODO(0.2 §4.2): `map`, `derivative`, `integrate_from` and
//! `bernstein_bilinear` collect into a `Vec` on every call; the evaluation
//! paths must not allocate. Store derived polynomials at construction and
//! build fixed-capacity outputs in place.
//!
//! Bernstein-basis polynomials with a fixed coefficient capacity and
//! a runtime degree: `Bern<T, CAP>`.
//!
//! Bernstein form is the working representation of this crate: it is
//! the form CAD data arrives in (Bézier control points), evaluation by
//! de Casteljau's algorithm uses only field operations (so it is
//! exact over `Rational`), and the product/integral/derivative
//! formulas are closed-form with rational coefficients.
//!
//! `CAP` is a *capacity*, not the degree: a `Bern<T, 9>` can hold any
//! polynomial of degree ≤ 8. Operations that grow the degree
//! (product, integral) take the output capacity as a separate const
//! parameter, so the growth is visible in the types.

use core::ops::{Add, Mul, Sub};

use crate::scalar::Field;

/// Binomial coefficient C(n, k) as an integer (exact; used only for
/// small n — Bernstein degrees in this crate are ≤ 8).
pub(crate) fn binom(n: usize, k: usize) -> i64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut acc: i128 = 1;
    for i in 0..k {
        acc = acc * (n - i) as i128 / (i + 1) as i128;
    }
    acc as i64
}

/// A polynomial in Bernstein form over `[0, 1]`: coefficients
/// `coeffs[0..=degree]`, value `Σ coeffs[i] · B_i^degree(t)`.
#[derive(Clone, Debug, PartialEq)]
pub struct Bern<T, const CAP: usize> {
    coeffs: [T; CAP],
    len: usize, // degree + 1
}

impl<T: Clone, const CAP: usize> Bern<T, CAP> {
    /// Build from coefficients (index = Bernstein index). Panics if
    /// more than `CAP` coefficients are given or the slice is empty.
    pub fn from_coeffs(coeffs: &[T]) -> Self {
        assert!(
            !coeffs.is_empty(),
            "a polynomial needs at least one coefficient"
        );
        assert!(coeffs.len() <= CAP, "coefficient count exceeds capacity");
        let arr = core::array::from_fn(|i| {
            if i < coeffs.len() {
                coeffs[i].clone()
            } else {
                coeffs[0].clone()
            }
        });
        Bern {
            coeffs: arr,
            len: coeffs.len(),
        }
    }

    /// The constant polynomial.
    pub fn constant(v: T) -> Self {
        Bern {
            coeffs: core::array::from_fn(|_| v.clone()),
            len: 1,
        }
    }

    /// Polynomial degree.
    pub fn degree(&self) -> usize {
        self.len - 1
    }

    /// The Bernstein coefficients, `coeffs()[i]` for `i ≤ degree`.
    pub fn coeffs(&self) -> &[T] {
        &self.coeffs[..self.len]
    }

    /// One coefficient.
    pub fn coeff(&self, i: usize) -> T {
        debug_assert!(i < self.len);
        self.coeffs[i].clone()
    }

    /// Apply a function to every coefficient, changing the
    /// coefficient type (e.g. conjugate a complex polynomial, or take
    /// real parts). Output capacity may differ.
    pub fn map<V: Clone, const CO: usize>(&self, f: impl Fn(T) -> V) -> Bern<V, CO> {
        assert!(self.len <= CO, "map exceeds output capacity");
        // Fixed-capacity, in place (spec §4.2): no allocation. Unused
        // slots mirror `from_coeffs` (a clone of the first coefficient).
        let first = f(self.coeffs[0].clone());
        let coeffs = core::array::from_fn(|i| {
            if i < self.len {
                f(self.coeffs[i].clone())
            } else {
                first.clone()
            }
        });
        Bern {
            coeffs,
            len: self.len,
        }
    }
}

impl<T, const CAP: usize> Bern<T, CAP>
where
    T: Clone + Add<Output = T>,
{
    /// Evaluate at `t` by de Casteljau's algorithm: repeated linear
    /// interpolation, field operations only — exact over `Rational`.
    pub fn eval<S: Field>(&self, t: S) -> T
    where
        T: Mul<S, Output = T>,
    {
        let mut work = self.coeffs.clone();
        let u = S::one() - t.clone();
        for r in 1..self.len {
            for i in 0..(self.len - r) {
                work[i] = work[i].clone() * u.clone() + work[i + 1].clone() * t.clone();
            }
        }
        work[0].clone()
    }
}

impl<T, const CAP: usize> Bern<T, CAP>
where
    T: Clone + Add<Output = T> + Sub<Output = T>,
{
    /// The derivative, again in Bernstein form (degree one less;
    /// a constant's derivative is the zero constant).
    pub fn derivative<S: Field>(&self) -> Self
    where
        T: Mul<S, Output = T>,
    {
        if self.len == 1 {
            let z = self.coeffs[0].clone() - self.coeffs[0].clone();
            return Bern::from_coeffs(&[z]);
        }
        let n = S::from_i64(self.degree() as i64);
        let len = self.len - 1;
        // Fixed-capacity, in place (spec §4.2): no allocation.
        let diff = |i: usize| (self.coeffs[i + 1].clone() - self.coeffs[i].clone()) * n.clone();
        let first = diff(0);
        let coeffs = core::array::from_fn(|i| if i < len { diff(i) } else { first.clone() });
        Bern { coeffs, len }
    }

    /// The integral curve starting at `start`:
    /// `F(t) = start + ∫₀ᵗ p`, in Bernstein form (degree one more).
    /// `F`'s coefficients are `start` plus the scaled partial sums of
    /// `p`'s — for a hodograph `p` and a start point, these are
    /// exactly the Bézier control points of the integrated curve.
    pub fn integrate_from<S: Field, const CO: usize>(&self, start: T) -> Bern<T, CO>
    where
        T: Mul<S, Output = T> + core::ops::Div<S, Output = T>,
    {
        assert!(self.len < CO, "integral exceeds output capacity");
        let n1 = S::from_i64(self.len as i64); // degree + 1
        let len = self.len + 1;
        // Fixed-capacity, in place (spec §4.2): no allocation.
        // Coefficient k >= 1 is start + (sum_{j<k} p_j) / n1; the
        // partial sum is recomputed per coefficient (degree <= 8).
        let coeff = |k: usize| -> T {
            if k == 0 {
                return start.clone();
            }
            let mut acc = start.clone() - start.clone(); // zero of the coefficient type
            for c in self.coeffs.iter().take(k) {
                acc = acc + c.clone();
            }
            start.clone() + acc / n1.clone()
        };
        let first = start.clone();
        let coeffs = core::array::from_fn(|i| if i < len { coeff(i) } else { first.clone() });
        Bern { coeffs, len }
    }
}

impl<S: Field, const CAP: usize> Bern<S, CAP> {
    /// The definite integral from 0 to 1: the mean of the
    /// coefficients. Exact over `Rational` — this is how PH arc
    /// lengths become exact fractions.
    pub fn integral_01(&self) -> S {
        let mut acc = S::zero();
        for c in self.coeffs() {
            acc = acc + c.clone();
        }
        acc / S::from_i64(self.len as i64)
    }

    /// The integral polynomial `F(t) = ∫₀ᵗ p`, in Bernstein form
    /// (degree one more): `F`'s coefficients are the scaled partial
    /// sums of `p`'s.
    pub fn integral<const CO: usize>(&self) -> Bern<S, CO> {
        self.integrate_from::<S, CO>(S::zero())
    }

    /// Bernstein product: the polynomial product, in Bernstein form.
    /// Panics if the product degree exceeds the output capacity.
    pub fn product<const CO: usize>(&self, other: &Self) -> Bern<S, CO> {
        bernstein_bilinear(self, other, |a, b| a * b, S::zero())
    }
}

/// The Bernstein product under a bilinear form: given `a` (degree m)
/// and `b` (degree n) with coefficients in `T` and `U`, and
/// `f : (T, U) -> V`, returns the degree-(m+n) polynomial
/// `Σ_k [Σ_{i+j=k} C(m,i)C(n,j)/C(m+n,k) · f(a_i, b_j)] · B_k^{m+n}`.
/// With `f` a product or inner product this is the Bernstein form of
/// the pointwise product polynomial — the construction behind every
/// hodograph and speed polynomial in this crate.
///
/// Binomial weights are applied as three separate field operations
/// (never multiplied out in machine integers), so the result is exact
/// over `Rational` for the degrees this crate uses (≤ 8).
pub fn bernstein_bilinear<T, U, V, S, const CI: usize, const CO: usize>(
    a: &Bern<T, CI>,
    b: &Bern<U, CI>,
    f: impl Fn(T, U) -> V,
    zero: V,
) -> Bern<V, CO>
where
    T: Clone,
    U: Clone,
    V: Clone + Add<Output = V> + Mul<S, Output = V>,
    S: Field,
{
    let m = a.degree();
    let n = b.degree();
    let deg = m + n;
    assert!(deg < CO, "bilinear product exceeds output capacity");
    let len = deg + 1;
    // Fixed-capacity, in place (spec §4.2): no allocation.
    let coeff = |k: usize| -> V {
        let mut acc = zero.clone();
        let lo = k.saturating_sub(n);
        let hi = k.min(m);
        for i in lo..=hi {
            let j = k - i;
            // weight = C(m,i) C(n,j) / C(m+n,k)
            let w =
                S::from_i64(binom(m, i)) * S::from_i64(binom(n, j)) / S::from_i64(binom(deg, k));
            acc = acc + f(a.coeff(i), b.coeff(j)) * w;
        }
        acc
    };
    let first = coeff(0);
    let coeffs = core::array::from_fn(|k| if k < len { coeff(k) } else { first.clone() });
    Bern { coeffs, len }
}

// Manual serde impls: serde covers [T; N] only for N <= 32, and
// Bern's capacity is a generic const, so the coefficient sequence
// is serialised as a plain sequence and rebuilt via from_coeffs
// (which also re-validates the capacity).
#[cfg(feature = "serde")]
impl<T: Clone + serde::Serialize, const CAP: usize> serde::Serialize for Bern<T, CAP> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeSeq;
        let mut seq = serializer.serialize_seq(Some(self.coeffs().len()))?;
        for c in self.coeffs() {
            seq.serialize_element(c)?;
        }
        seq.end()
    }
}

#[cfg(feature = "serde")]
impl<'de, T: Clone + serde::Deserialize<'de>, const CAP: usize> serde::Deserialize<'de>
    for Bern<T, CAP>
{
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let v = alloc::vec::Vec::<T>::deserialize(deserializer)?;
        if v.is_empty() || v.len() > CAP {
            return Err(serde::de::Error::custom(
                "Bernstein coefficient count out of range for capacity",
            ));
        }
        Ok(Bern::from_coeffs(&v))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eval_matches_power_basis() {
        // p(t) = 1 + 2t + 3t^2 in Bernstein form (degree 2):
        // coeffs: p(0)=1; c1 = 1 + 2/2 = 2; c2 = 1+2+3 = 6.
        let p = Bern::<f64, 4>::from_coeffs(&[1.0, 2.0, 6.0]);
        assert!((p.eval(0.5) - (1.0 + 1.0 + 0.75)).abs() < 1e-15);
        assert!((p.eval(1.0) - 6.0).abs() < 1e-15);
        let d = p.derivative::<f64>();
        // p'(t) = 2 + 6t; Bernstein coeffs (deg 1): 2, 8.
        assert_eq!(d.coeffs(), &[2.0, 8.0]);
        assert!((p.integral_01() - 3.0).abs() < 1e-15); // 1 + 1 + 1
    }

    #[test]
    fn product_and_integral() {
        // Bernstein coeffs [1,2] (deg 1) is 1 + t; [1,0] is 1 - t.
        let a = Bern::<f64, 6>::from_coeffs(&[1.0, 2.0]);
        let b = Bern::<f64, 6>::from_coeffs(&[1.0, 0.0]);
        let p: Bern<f64, 6> = a.product(&b);
        // 1 - t^2 in Bernstein deg 2: [1, 1, 0]
        assert_eq!(p.coeffs(), &[1.0, 1.0, 0.0]);
        let int: Bern<f64, 6> = p.integral();
        assert!((int.eval(1.0) - (2.0 / 3.0)).abs() < 1e-15);
    }
}
