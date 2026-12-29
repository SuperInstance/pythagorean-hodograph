//! Piecewise PH curves: [`PhSpline`].
//!
//! A spline is *not* a single PH curve (it has no single speed
//! polynomial), so it does not implement [`PhCurve`]; it offers the
//! same queries piecewise. Parameterisation is by chord-weighted
//! segment breaks: the global parameter `u ∈ [0, 1]` is distributed
//! across segments in proportion to their chord lengths, so `u` is
//! roughly proportional to arc length along the spline — stated
//! plainly because the incumbent instead scales `u` by segment
//! count, which makes its parameter speed segment-count-dependent.
//!
//! Factories mirror the incumbent's two — Catmull-Rom through
//! points, and C¹ Hermite from (point, derivative) data — with one
//! correction: ours interpolate **all** the input points (the
//! incumbent's Catmull-Rom chain silently drops the first and last).

use alloc::vec::Vec;

use crate::curve::PhCurve;
use crate::error::{Error, Result};
use crate::geom::{Vec2, Vec3};
use crate::planar::PlanarPhQuintic;
use crate::scalar::{Field, Float};
use crate::spatial::SpatialPhQuintic;
use crate::SelectionPolicy;

/// A piecewise PH curve: segments plus the parameter breaks between
/// them.
#[derive(Clone, Debug)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct PhSpline<C: PhCurve> {
    segments: Vec<C>,
    /// Cumulative parameter breaks, `breaks[0] = 0`,
    /// `breaks[k+1] = 1`, monotone.
    breaks: Vec<C::S>,
    /// Cumulative arc lengths at the breaks.
    cumlen: Vec<C::S>,
    total: C::S,
}

impl<C: PhCurve> PhSpline<C> {
    /// Build from segments and per-segment parameter weights
    /// (positive; e.g. chord lengths). Weights are normalised
    /// internally.
    pub fn from_segments(segments: Vec<C>, weights: Vec<C::S>) -> Result<Self> {
        if segments.is_empty() || segments.len() != weights.len() {
            return Err(Error::Numerical {
                what: "spline needs one weight per segment",
            });
        }
        let zero = C::S::zero();
        let mut wsum = zero.clone();
        for w in &weights {
            if *w <= zero.clone() {
                return Err(Error::Numerical {
                    what: "spline weights must be positive",
                });
            }
            wsum = wsum + w.clone();
        }
        let mut breaks = Vec::with_capacity(segments.len() + 1);
        let mut cumlen = Vec::with_capacity(segments.len() + 1);
        breaks.push(zero.clone());
        cumlen.push(zero.clone());
        let mut acc = zero.clone();
        let mut lacc = zero;
        for (seg, w) in segments.iter().zip(weights.iter()) {
            acc = acc + w.clone();
            lacc = lacc + seg.total_arc_length();
            breaks.push(acc.clone() / wsum.clone());
            cumlen.push(lacc.clone());
        }
        Ok(PhSpline {
            segments,
            breaks,
            cumlen,
            total: lacc,
        })
    }

    /// The segments.
    pub fn segments(&self) -> &[C] {
        &self.segments
    }

    /// Cumulative arc lengths at the breaks (`cumlen[0] = 0`,
    /// `cumlen[k]` = total length of segments `0..k`). Crate-internal:
    /// the feedrate `FeedPath` implementation locates by arc length.
    #[allow(dead_code)] // read only by the `feedrate` FeedPath impls
    pub(crate) fn cumulative_lengths(&self) -> &[C::S] {
        &self.cumlen
    }

    /// Locate the segment and local parameter for global `u`.
    fn locate(&self, u: C::S) -> (usize, C::S) {
        let zero = C::S::zero();
        let one = C::S::one();
        if u <= zero.clone() {
            return (0, zero);
        }
        if u >= one.clone() {
            return (self.segments.len() - 1, one);
        }
        // Linear scan; segment counts in toolpaths are modest and
        // this keeps the code obviously correct.
        let mut k = 0;
        while k + 1 < self.segments.len() && self.breaks[k + 1] < u {
            k += 1;
        }
        let span = self.breaks[k + 1].clone() - self.breaks[k].clone();
        (k, (u - self.breaks[k].clone()) / span)
    }

    /// Point at global parameter `u ∈ [0, 1]`. Note `u` is
    /// chord-weighted, **not** an arc-length fraction — for
    /// arc-length stations use [`Self::param_at_arclength`] first.
    ///
    /// # Example
    /// ```
    /// use pythagorean_hodograph::{PhSpline, Vec2};
    /// let pts = [Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.5), Vec2::new(2.0, 0.0)];
    /// let spline = PhSpline::catmull_rom_planar(&pts).unwrap();
    /// let mid = spline.point(0.5);
    /// assert!(mid.x > 0.9 && mid.x < 1.1);
    /// ```
    pub fn point(&self, u: C::S) -> C::Point {
        let (k, t) = self.locate(u);
        self.segments[k].point(t)
    }

    /// Derivative with respect to the global parameter `u`
    /// (chain rule through the segment break).
    pub fn deriv(&self, u: C::S) -> C::Point
    where
        C::Point: core::ops::Div<C::S, Output = C::Point>,
    {
        let (k, t) = self.locate(u);
        let span = self.breaks[k + 1].clone() - self.breaks[k].clone();
        self.segments[k].deriv(t) / span
    }

    /// Speed with respect to the global parameter.
    pub fn speed(&self, u: C::S) -> C::S {
        let (k, t) = self.locate(u);
        let span = self.breaks[k + 1].clone() - self.breaks[k].clone();
        self.segments[k].speed(t) / span
    }

    /// Arc length from the start to global parameter `u`.
    pub fn arc_length(&self, u: C::S) -> C::S {
        let (k, t) = self.locate(u);
        self.cumlen[k].clone() + self.segments[k].arc_length(t)
    }

    /// Total arc length (sum of the segments' polynomial arc
    /// lengths — exact for exact scalars).
    ///
    /// These methods are *inherent* on `PhSpline`: a spline does
    /// not implement [`PhCurve`] (no single speed polynomial), so
    /// no trait import is needed — unlike single curves.
    ///
    /// # Example
    /// ```
    /// use pythagorean_hodograph::{PhSpline, Vec2};
    /// let pts = [Vec2::new(0.0, 0.0), Vec2::new(3.0, 4.0)];
    /// let spline = PhSpline::catmull_rom_planar(&pts).unwrap();
    /// assert!(spline.total_arc_length() >= 5.0);
    /// ```
    pub fn total_arc_length(&self) -> C::S {
        self.total.clone()
    }

    /// Arc-length inversion across the whole spline: walk segments
    /// by length, then invert within the segment. `s` outside
    /// `[0, total_arc_length()]` is `Error::ArclengthOutOfRange`.
    ///
    /// # Example
    /// ```
    /// use pythagorean_hodograph::{PhSpline, Vec2};
    /// let pts = [Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.5), Vec2::new(2.0, 0.0)];
    /// let spline = PhSpline::catmull_rom_planar(&pts).unwrap();
    /// let total = spline.total_arc_length();
    /// let u = spline.param_at_arclength(0.6 * total).unwrap();
    /// let p = spline.point(u); // the point at 60% of the route
    /// # let _ = p;
    /// ```
    pub fn param_at_arclength(&self, s: C::S) -> Result<C::S>
    where
        C::S: Float,
    {
        if s < C::S::zero() || s > self.total.clone() {
            return Err(Error::ArclengthOutOfRange);
        }
        let mut k = 0;
        while k + 1 < self.segments.len() && self.cumlen[k + 1] < s {
            k += 1;
        }
        // Clamp into the segment's own range: at a joint, rounding
        // in the cumulative sums can put s one ulp past the
        // segment's total, and the segment is right to reject
        // out-of-range requests — absorbing that rounding is the
        // spline's job, not the caller's.
        let seg_total = self.segments[k].total_arc_length();
        let mut local_s = s - self.cumlen[k].clone();
        if local_s > seg_total {
            local_s = seg_total;
        }
        if local_s < C::S::zero() {
            local_s = C::S::zero();
        }
        let local = self.segments[k].param_at_arclength(local_s)?;
        Ok(self.breaks[k].clone() + local * (self.breaks[k + 1].clone() - self.breaks[k].clone()))
    }
}

/// Chord-length weights for a point sequence.
fn chord_weights<P: Clone, S: Float>(pts: &[P], dist: impl Fn(P, P) -> S) -> Vec<S> {
    pts.windows(2)
        .map(|w| dist(w[0].clone(), w[1].clone()))
        .collect()
}

impl<S: Float> PhSpline<PlanarPhQuintic<S>> {
    /// Planar PH spline through points, derivatives from
    /// Catmull-Rom differences (all points interpolated).
    ///
    /// Signature: `catmull_rom_planar(points: &[Vec2<S>]) ->
    /// Result<PhSpline<PlanarPhQuintic<S>>>`.
    ///
    /// # Input constraints and errors
    /// Needs at least two points (fewer is `Error::Numerical`,
    /// from the Hermite factory it delegates to). A station whose
    /// derived Catmull-Rom derivative is zero surfaces as
    /// `Error::ZeroDerivative` — that happens with duplicate
    /// consecutive points, or a path that exactly backtracks so a
    /// station's two neighbours coincide. Deduplicate waypoints
    /// first. Otherwise the call succeeds; `unwrap()` after
    /// validation is reasonable, propagate in library code.
    ///
    /// # Example
    /// ```
    /// use pythagorean_hodograph::{PhSpline, Vec2};
    /// let pts = [Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.5), Vec2::new(2.0, 0.0)];
    /// let spline = PhSpline::catmull_rom_planar(&pts).unwrap();
    /// let total = spline.total_arc_length();
    /// let u = spline.param_at_arclength(0.5 * total).unwrap();
    /// let halfway = spline.point(u);
    /// # let _ = halfway;
    /// ```
    pub fn catmull_rom_planar(points: &[Vec2<S>]) -> Result<Self> {
        let data = catmull_rom_data(points);
        // Splines use the default selection policy (spec §3.3).
        Self::hermite_planar(&data, SelectionPolicy::default())
    }

    /// Planar PH spline from C¹ Hermite data, choosing each
    /// segment's branch by `policy`. Needs at least two data
    /// points; any segment error (e.g. a zero derivative,
    /// `Error::ZeroDerivative`) aborts the whole spline.
    ///
    /// # Example
    /// ```
    /// use pythagorean_hodograph::{PhSpline, SelectionPolicy, Vec2};
    /// let data = [
    ///     (Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
    ///     (Vec2::new(1.0, 1.0), Vec2::new(0.0, 1.0)),
    /// ];
    /// let spline = PhSpline::hermite_planar(&data, SelectionPolicy::MinBendingJ).unwrap();
    /// assert!(spline.total_arc_length() > 1.0);
    /// ```
    pub fn hermite_planar(data: &[(Vec2<S>, Vec2<S>)], policy: SelectionPolicy) -> Result<Self> {
        if data.len() < 2 {
            return Err(Error::Numerical {
                what: "Hermite spline needs at least two data points",
            });
        }
        let mut segments = Vec::with_capacity(data.len() - 1);
        for w in data.windows(2) {
            let (p0, d0) = w[0].clone();
            let (p1, d1) = w[1].clone();
            segments.push(PlanarPhQuintic::hermite_c1_best(p0, d0, p1, d1, policy)?);
        }
        let pts: Vec<Vec2<S>> = data.iter().map(|d| d.0.clone()).collect();
        let weights = chord_weights(&pts, |a, b| (a - b).norm_sq().sqrt());
        Self::from_segments(segments, weights)
    }
}

impl<S: Float> PhSpline<SpatialPhQuintic<S>> {
    /// Spatial PH spline through points, derivatives from
    /// Catmull-Rom differences (all points interpolated), with
    /// Euler–Rodrigues frames made continuous across segments by
    /// pre-image sign alignment (DECISIONS D5).
    ///
    /// Input constraints mirror
    /// [`PhSpline<PlanarPhQuintic<S>>::catmull_rom_planar`]:
    /// at least two points; zero derived derivatives (duplicates,
    /// exact backtracking) surface as `Error::ZeroDerivative`.
    ///
    /// # Example
    /// ```
    /// use pythagorean_hodograph::{PhSpline, Vec3};
    /// let pts = [Vec3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.5, 0.2), Vec3::new(2.0, 0.0, 0.0)];
    /// let spline = PhSpline::catmull_rom_spatial(&pts).unwrap();
    /// assert!(spline.total_arc_length() > 2.0);
    /// ```
    pub fn catmull_rom_spatial(points: &[Vec3<S>]) -> Result<Self> {
        let data = catmull_rom_data(points);
        // Splines use the default selection policy (spec §3.3).
        Self::hermite_spatial(&data, SelectionPolicy::default())
    }

    /// Spatial PH spline from C¹ Hermite data, choosing each
    /// segment's branch by `policy`, then aligning pre-image signs
    /// so the ERF is continuous at the joints. Needs at least two
    /// data points; any segment error aborts the whole spline.
    ///
    /// # Example
    /// ```
    /// use pythagorean_hodograph::{PhSpline, SelectionPolicy, Vec3};
    /// let data = [
    ///     (Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.2, 1.0, 0.0)),
    ///     (Vec3::new(1.0, 0.3, 0.2), Vec3::new(0.2, -1.0, 0.3)),
    /// ];
    /// let spline = PhSpline::hermite_spatial(&data, SelectionPolicy::MinBendingJ).unwrap();
    /// assert!(spline.total_arc_length() > 1.0);
    /// ```
    pub fn hermite_spatial(data: &[(Vec3<S>, Vec3<S>)], policy: SelectionPolicy) -> Result<Self> {
        if data.len() < 2 {
            return Err(Error::Numerical {
                what: "Hermite spline needs at least two data points",
            });
        }
        let mut segments: Vec<SpatialPhQuintic<S>> = Vec::with_capacity(data.len() - 1);
        for w in data.windows(2) {
            let (p0, d0) = w[0].clone();
            let (p1, d1) = w[1].clone();
            segments.push(SpatialPhQuintic::hermite_c1_best(p0, d0, p1, d1, policy)?);
        }
        // Gauge alignment at C¹ joints (spec §6.2): with B = A₂^(k−1),
        // C = A₀^(k) sharing a Hopf image, C = B·u for a unit u in
        // span{1, i}. Compute u = B*·C / |B|², then replace segment k by
        // gauge_rotated(cos φ, −sin φ) with φ = atan2(u.x, u.w), i.e.
        // right-multiply by conj(u)/|u| so the new start is B. The ERF
        // is continuous and every segment's geometry is unchanged.
        for k in 1..segments.len() {
            let b = segments[k - 1].preimage()[2].clone();
            let c = segments[k].preimage()[0].clone();
            let bnorm = b.clone().norm_sq();
            if bnorm.is_zero() {
                continue;
            }
            let u = (b.clone().conj() * c) / bnorm;
            let unorm = (u.w.clone() * u.w.clone() + u.x.clone() * u.x.clone()).sqrt();
            if unorm > S::zero() {
                let cos = u.w / unorm.clone();
                let sin = -(u.x / unorm);
                segments[k] = segments[k].gauge_rotated(cos, sin)?;
            }
        }
        let pts: Vec<Vec3<S>> = data.iter().map(|d| d.0.clone()).collect();
        let weights = chord_weights(&pts, |a, b| (a - b).norm_sq().sqrt());
        Self::from_segments(segments, weights)
    }
}

/// Catmull-Rom tangents for a point sequence: interior tangents are
/// half the difference of neighbours; end tangents are the end
/// chords.
fn catmull_rom_data<P, S>(points: &[P]) -> Vec<(P, P)>
where
    P: Clone
        + core::ops::Sub<Output = P>
        + core::ops::Mul<S, Output = P>
        + core::ops::Div<S, Output = P>,
    S: Float,
{
    let n = points.len();
    let two = S::one() + S::one();
    let mut data = Vec::with_capacity(n);
    for i in 0..n {
        let d = if i == 0 {
            points[1].clone() - points[0].clone()
        } else if i == n - 1 {
            points[n - 1].clone() - points[n - 2].clone()
        } else {
            (points[i + 1].clone() - points[i - 1].clone()) / two.clone()
        };
        data.push((points[i].clone(), d));
    }
    data
}

// Note: no cubic spline factory is offered — cubic Hermite data are
// generically incompatible (DECISIONS D7), so a cubic spline type
// would be a promise the mathematics does not keep.
