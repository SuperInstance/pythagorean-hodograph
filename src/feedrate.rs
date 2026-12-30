//! Feedrate planning and real-time interpolation along PH paths
//! (feature `feedrate`; 0.2, spec §9–§10). **Experimental until 1.0**
//! (decision D2): the API is expected to change once it has real use.
//!
//! # The two halves
//!
//! 1. [`Profile::plan`] computes a time-optimal (for the discretised
//!    problem) speed profile `v(s)` along the path's exact arc length
//!    under a feed limit, an optional tangential acceleration limit and
//!    **per-drive-axis** velocity and acceleration limits. Algorithm:
//!    TOPP-RA (Pham & Pham 2018) in the variables `x = ṡ²`, `u = s̈`,
//!    with the *interpolation* discretisation (constraints at both ends
//!    of every interval), on a curvature-aware arc-length grid, followed
//!    by a verify-and-refine loop that checks every constraint at
//!    `verify_subsamples` points inside every interval.
//! 2. [`Interpolator`] samples the profile at a fixed period `Δt` and
//!    maps each commanded arc length `S_k = s(k·Δt)` to the curve
//!    parameter by safeguarded Newton on the *polynomial* arc-length
//!    function — the Farouki–Shah idea (no Taylor truncation, so no
//!    drift: every sample targets an absolute arc length).
//!
//! # Why PH curves make this clean
//!
//! For a PH curve, `s(ξ)` is a polynomial, the unit tangent is
//! `T = r′/σ` and the curvature vector is `K = dT/ds =
//! (σ r″ − σ′ r′)/σ³` — rational functions of ξ with no square root.
//! Per-axis velocity is `v_j = T_j ṡ` and per-axis acceleration is
//! `a_j = T_j s̈ + K_j ṡ²`, so every constraint is **linear** in
//! `(u, x) = (s̈, ṡ²)` at a fixed `s`: each TOPP-RA step is a
//! two-variable linear programme, solved exactly by the crate's own
//! 2-D LP routine (no dependency).
//!
//! # What is and is not promised
//!
//! - Constraints hold at every grid point up to LP round-off, and at
//!   `verify_subsamples` points per interval within relative
//!   `tolerance` ([`PlanReport`] records the worst ratios). Between
//!   check points they are not proven.
//! - Velocity and acceleration only. No jerk limit (S-curves), no
//!   look-ahead across separately planned paths, no chord-error or
//!   tool compensation — those belong to the companion CNC crate
//!   (decision D2).
//! - `f64` only. Time must not be accumulated in `f32`: at 10 kHz for
//!   one hour, `t = 3600 s` has an `f32` ulp of 2.4e-4 s, larger than
//!   the 1e-4 s period.

use alloc::vec::Vec;

use crate::error::{Error, Result};

/// Kinematic limits for a `D`-axis machine (D = 2 planar, 3 spatial).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Limits<const D: usize> {
    /// Maximum path speed `|ṡ|` (length units per second). Finite, > 0.
    pub feed: f64,
    /// Maximum `|s̈|`, or `None` for no tangential limit.
    pub tangential_accel: Option<f64>,
    /// Maximum `|v_j|` per drive axis; `f64::INFINITY` = unlimited.
    pub axis_velocity: [f64; D],
    /// Maximum `|a_j|` per drive axis; `f64::INFINITY` = unlimited.
    pub axis_accel: [f64; D],
}

impl<const D: usize> Limits<D> {
    /// Feed plus per-axis limits, no tangential limit.
    pub fn new(feed: f64, axis_velocity: [f64; D], axis_accel: [f64; D]) -> Self {
        Limits {
            feed,
            tangential_accel: None,
            axis_velocity,
            axis_accel,
        }
    }

    /// The classical three-phase (trapezoidal) profile: feed and a
    /// tangential acceleration limit only; axes unlimited. On any path
    /// the planned profile is the trapezoid in arc length (spec §9.5).
    pub fn three_phase(feed: f64, accel: f64) -> Self {
        Limits {
            feed,
            tangential_accel: Some(accel),
            axis_velocity: [f64::INFINITY; D],
            axis_accel: [f64::INFINITY; D],
        }
    }

    /// The same limits with a tangential acceleration limit.
    pub fn with_tangential_accel(mut self, accel: f64) -> Self {
        self.tangential_accel = Some(accel);
        self
    }

    /// Check the preconditions (spec §9.1): `feed` finite and positive;
    /// `tangential_accel`, if present, finite and positive; every axis
    /// limit positive and not NaN (∞ allowed); and the acceleration is
    /// bounded —
    /// either a tangential limit is present or every `axis_accel` is
    /// finite. Violations are [`Error::InvalidInput`].
    pub fn validate(&self) -> Result<()> {
        if !(self.feed.is_finite() && self.feed > 0.0) {
            return Err(Error::InvalidInput {
                what: "feed must be finite and > 0",
            });
        }
        if let Some(a) = self.tangential_accel {
            if !(a.is_finite() && a > 0.0) {
                return Err(Error::InvalidInput {
                    what: "tangential_accel must be finite and > 0",
                });
            }
        }
        for j in 0..D {
            let v = self.axis_velocity[j];
            let a = self.axis_accel[j];
            if v.is_nan() || v <= 0.0 {
                return Err(Error::InvalidInput {
                    what: "axis_velocity must be > 0 and not NaN",
                });
            }
            if a.is_nan() || a <= 0.0 {
                return Err(Error::InvalidInput {
                    what: "axis_accel must be > 0 and not NaN",
                });
            }
        }
        if self.tangential_accel.is_none() && self.axis_accel.iter().any(|a| !a.is_finite()) {
            return Err(Error::InvalidInput {
                what: "acceleration is unbounded: no tangential limit and an infinite axis_accel",
            });
        }
        Ok(())
    }
}

/// Planner options. Construct with `PlanOptions { field: value,
/// ..Default::default() }`.
#[derive(Clone, Debug, PartialEq)]
pub struct PlanOptions {
    /// Minimum number of grid intervals before refinement (default 128):
    /// the initial grid has `Δs ≤ length / min_intervals`.
    pub min_intervals: usize,
    /// Maximum tangent turning per initial grid interval, radians
    /// (default 5° = 0.0872…).
    pub max_turn_step: f64,
    /// Check points per interval in the verify-and-refine loop
    /// (default 16).
    pub verify_subsamples: usize,
    /// Relative tolerance for the verified constraint ratios (default
    /// 1e-3).
    pub tolerance: f64,
    /// Maximum verify-and-refine rounds (default 8).
    pub max_refinements: usize,
    /// Path speed at s = 0 (default 0).
    pub start_speed: f64,
    /// Path speed at s = length (default 0).
    pub end_speed: f64,
    /// A joint whose tangent direction jumps by more than this angle
    /// (radians) forces the speed to zero there (default 1e-6).
    pub corner_angle: f64,
}

impl Default for PlanOptions {
    fn default() -> Self {
        PlanOptions {
            min_intervals: 128,
            max_turn_step: 5.0_f64.to_radians(),
            verify_subsamples: 16,
            tolerance: 1e-3,
            max_refinements: 8,
            start_speed: 0.0,
            end_speed: 0.0,
            corner_angle: 1e-6,
        }
    }
}

/// A point on a [`FeedPath`]: segment index and the segment's own curve
/// parameter in `[0, 1]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Location {
    /// Segment index (0 for a single curve).
    pub segment: usize,
    /// The segment's curve parameter ξ ∈ [0, 1].
    pub param: f64,
}

/// Geometry at a [`Location`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PathGeometry<const D: usize> {
    /// The point `r(ξ)`.
    pub point: [f64; D],
    /// The unit tangent `T = r′/σ`.
    pub tangent: [f64; D],
    /// The curvature vector `K = dT/ds = (σ r″ − σ′ r′)/σ³`
    /// (magnitude = curvature).
    pub curvature: [f64; D],
}

/// A joint between two segments of a piecewise path.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Joint {
    /// Arc length of the joint from the start of the path.
    pub s: f64,
    /// End of the earlier segment (`param == 1`).
    pub before: Location,
    /// Start of the later segment (`param == 0`).
    pub after: Location,
}

/// A path the planner and interpolator can drive along: anything with
/// an exact arc length, a locator, and tangent/curvature geometry.
///
/// Implemented for [`PlanarPhQuintic`](crate::PlanarPhQuintic),
/// [`PlanarPhCubic`](crate::PlanarPhCubic) (D = 2),
/// [`SpatialPhQuintic`](crate::SpatialPhQuintic) (D = 3) over any
/// `S: Float`, and for [`PhSpline`](crate::PhSpline) of those.
pub trait FeedPath<const D: usize> {
    /// Total arc length.
    fn length(&self) -> f64;
    /// Precondition check before planning: [`Error::ZeroSpeed`] if σ
    /// vanishes anywhere on a segment (spec §9.2). Default: `Ok(())`.
    fn validate(&self) -> Result<()> {
        Ok(())
    }
    /// The location at arc length `s` (clamped to `[0, length]`),
    /// warm-started from `hint`. A joint's `s` belongs to the later
    /// segment (param 0). Contract: `|arc_length_at(result) − s| ≤
    /// 1e-12·length` (plus one ulp of `length`). Allocation-free.
    fn locate(&self, s: f64, hint: Option<Location>) -> Location;
    /// Arc length from the start of the path to `at`.
    fn arc_length_at(&self, at: Location) -> f64;
    /// Point, unit tangent and curvature vector at `at`.
    fn geometry(&self, at: Location) -> PathGeometry<D>;
    /// Segment joints in increasing `s` (empty for a single curve).
    fn joints(&self) -> Vec<Joint> {
        Vec::new()
    }
    /// Arc lengths the planner should include as grid knots (e.g.
    /// curvature extrema). Default: none. Purely an accuracy hint.
    fn grid_hints(&self) -> Vec<f64> {
        Vec::new()
    }
}

/// Which constraint limited the acceleration on a grid interval.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Binding {
    /// The feed limit caps the speed.
    Feed,
    /// The tangential acceleration limit.
    TangentialAccel,
    /// Axis `j`'s velocity limit caps the speed.
    AxisVelocity(usize),
    /// Axis `j`'s acceleration limit.
    AxisAccel(usize),
    /// Speed is held down so the remaining path stays feasible
    /// (deceleration ahead of a downstream limit or the end).
    Downstream,
    /// A forced stop (corner or a zero start/end speed boundary).
    Stop,
}

/// Instantaneous state along the profile.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PathState {
    /// Time since the start.
    pub t: f64,
    /// Arc length travelled.
    pub s: f64,
    /// Path speed `ṡ`.
    pub speed: f64,
    /// Path acceleration `s̈` (piecewise constant; at an interval
    /// boundary, the value of the interval that starts there).
    pub accel: f64,
}

/// What the verify-and-refine loop found.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlanReport {
    /// Grid intervals in the final profile.
    pub intervals: usize,
    /// Refinement rounds used.
    pub refinements: usize,
    /// Worst checked ratio of (speed or axis velocity) to its limit.
    pub worst_velocity_ratio: f64,
    /// Worst checked ratio of (tangential or axis acceleration) to its
    /// limit.
    pub worst_accel_ratio: f64,
}

/// A speed profile along arc length: grid knots `s_i`, squared speeds
/// `x_i = ṡ²` at the knots and a constant `u_i = s̈` on each interval
/// (`x_{i+1} = x_i + 2 u_i (s_{i+1} − s_i)`), so `s(t)` is piecewise
/// quadratic and time is exact: `Δt_i = 2Δs_i / (ṡ_i + ṡ_{i+1})`.
#[derive(Clone, Debug, PartialEq)]
pub struct Profile {
    grid: Vec<f64>,
    x: Vec<f64>,
    u: Vec<f64>,
    times: Vec<f64>,
    bindings: Vec<Binding>,
    report: PlanReport,
}

impl Profile {
    /// Plan a time-optimal profile along `path` (spec §9).
    ///
    /// Errors: [`Error::InvalidInput`] for invalid limits or options
    /// (non-finite or negative speeds, `tolerance ≤ 0`,
    /// `verify_subsamples == 0`, `min_intervals == 0`);
    /// [`Error::ZeroSpeed`] from [`FeedPath::validate`];
    /// [`Error::Infeasible`] when `start_speed`/`end_speed` cannot be
    /// met or the verified ratios exceed `1 + tolerance` after
    /// `max_refinements` rounds.
    pub fn plan<P, const D: usize>(
        path: &P,
        limits: &Limits<D>,
        options: &PlanOptions,
    ) -> Result<Profile>
    where
        P: FeedPath<D> + ?Sized,
    {
        limits.validate()?;
        if options.tolerance.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return Err(Error::InvalidInput {
                what: "tolerance must be > 0",
            });
        }
        if options.verify_subsamples == 0 {
            return Err(Error::InvalidInput {
                what: "verify_subsamples must be > 0",
            });
        }
        if options.min_intervals == 0 {
            return Err(Error::InvalidInput {
                what: "min_intervals must be > 0",
            });
        }
        if !(options.start_speed >= 0.0 && options.start_speed.is_finite()) {
            return Err(Error::InvalidInput {
                what: "start_speed must be finite and >= 0",
            });
        }
        if !(options.end_speed >= 0.0 && options.end_speed.is_finite()) {
            return Err(Error::InvalidInput {
                what: "end_speed must be finite and >= 0",
            });
        }
        path.validate()?;
        let total = path.length();
        if !(total > 0.0 && total.is_finite()) {
            return Err(Error::InvalidInput {
                what: "path length must be finite and > 0",
            });
        }
        let joints = path.joints();
        let mut grid = build_initial_grid::<D, P>(path, options, &joints, total);
        let x_end = options.end_speed * options.end_speed;
        let x_start = options.start_speed * options.start_speed;
        let mut rounds = 0usize;
        loop {
            let gp =
                plan_on_grid::<D, P>(path, limits, options, &grid, &joints, total, x_start, x_end)?;
            let n = grid.len() - 1;
            let mut worst_v = 0.0_f64;
            let mut worst_a = 0.0_f64;
            let mut split = alloc::vec![false; n];
            for (i, split_i) in split.iter_mut().enumerate() {
                let (rv, ra) = verify_interval::<D, P>(
                    path, limits, options, &grid, &gp.x, &gp.u, i, &joints, total,
                );
                worst_v = worst_v.max(rv);
                worst_a = worst_a.max(ra);
                if rv > 1.0 + options.tolerance || ra > 1.0 + options.tolerance {
                    *split_i = true;
                }
            }
            if worst_v <= 1.0 + options.tolerance && worst_a <= 1.0 + options.tolerance {
                let mut bindings = Vec::with_capacity(n);
                for i in 0..n {
                    let d = grid[i + 1] - grid[i];
                    bindings.push(binding_for_interval::<D>(
                        &gp.omega[i],
                        gp.u[i],
                        gp.x[i],
                        d,
                        gp.ksets[i + 1],
                        gp.corners[i + 1],
                    ));
                }
                let mut times = Vec::with_capacity(n + 1);
                times.push(0.0);
                for i in 0..n {
                    let d = grid[i + 1] - grid[i];
                    let v0 = m_sqrt(gp.x[i].max(0.0));
                    let v1 = m_sqrt(gp.x[i + 1].max(0.0));
                    let denom = v0 + v1;
                    if denom <= 0.0 {
                        return Err(Error::Numerical {
                            what: "interval with both endpoint speeds zero",
                        });
                    }
                    let dt = 2.0 * d / denom;
                    let t = times[i] + dt;
                    times.push(t);
                }
                return Ok(Profile {
                    grid,
                    x: gp.x,
                    u: gp.u,
                    times,
                    bindings,
                    report: PlanReport {
                        intervals: n,
                        refinements: rounds,
                        worst_velocity_ratio: worst_v,
                        worst_accel_ratio: worst_a,
                    },
                });
            }
            if rounds >= options.max_refinements {
                return Err(Error::Infeasible {
                    what: "verified constraint ratios exceed tolerance within max_refinements",
                });
            }
            let mut new_grid = Vec::with_capacity(grid.len() + n);
            new_grid.push(grid[0]);
            for i in 0..n {
                if split[i] {
                    let m = 0.5 * (grid[i] + grid[i + 1]);
                    if m > grid[i] && m < grid[i + 1] {
                        new_grid.push(m);
                    }
                }
                new_grid.push(grid[i + 1]);
            }
            grid = new_grid;
            rounds += 1;
        }
    }

    /// The classical constant-feed profile (Farouki & Shah 1996): speed
    /// `feed` on all of `[0, length]`, jumping from and to rest at the
    /// ends (no acceleration limit). One interval; duration
    /// `length / feed`. [`Error::InvalidInput`] unless both are finite
    /// and > 0.
    pub fn constant(length: f64, feed: f64) -> Result<Profile> {
        if !(length.is_finite() && length > 0.0 && feed.is_finite() && feed > 0.0) {
            return Err(Error::InvalidInput {
                what: "constant profile needs finite length and feed, both > 0",
            });
        }
        let v2 = feed * feed;
        Ok(Profile {
            grid: alloc::vec![0.0, length],
            x: alloc::vec![v2, v2],
            u: alloc::vec![0.0],
            times: alloc::vec![0.0, length / feed],
            bindings: alloc::vec![Binding::Feed],
            report: PlanReport {
                intervals: 1,
                refinements: 0,
                worst_velocity_ratio: 1.0,
                worst_accel_ratio: 1.0,
            },
        })
    }

    /// Total time.
    pub fn duration(&self) -> f64 {
        *self.times.last().unwrap_or(&0.0)
    }

    /// Total arc length.
    pub fn length(&self) -> f64 {
        *self.grid.last().unwrap_or(&0.0)
    }

    /// State at time `t`, clamped to `[0, duration]`. Allocation-free
    /// (binary search over the interval start times).
    pub fn state_at(&self, t: f64) -> PathState {
        let n = self.u.len();
        let total_t = self.duration();
        if n == 0 {
            return PathState {
                t: 0.0,
                s: 0.0,
                speed: 0.0,
                accel: 0.0,
            };
        }
        if t >= total_t {
            return PathState {
                t: total_t,
                s: self.length(),
                speed: m_sqrt(self.x[n].max(0.0)),
                accel: self.u[n - 1],
            };
        }
        let tc = if t <= 0.0 { 0.0 } else { t };
        // binary search: times[i] <= tc < times[i+1], i clamped to 0..n-1
        let mut lo = 0usize;
        let mut hi = n; // interval break index
        while lo + 1 < hi {
            let mid = (lo + hi) / 2;
            if self.times[mid] <= tc {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let i = lo.min(n - 1);
        let tau = tc - self.times[i];
        let vi = m_sqrt(self.x[i].max(0.0));
        let s = self.grid[i] + vi * tau + 0.5 * self.u[i] * tau * tau;
        PathState {
            t: tc,
            s,
            speed: vi + self.u[i] * tau,
            accel: self.u[i],
        }
    }

    /// Path speed at arc length `s` (clamped): `√x(s)`.
    pub fn speed_at_arclength(&self, s: f64) -> f64 {
        let n = self.u.len();
        if n == 0 {
            return 0.0;
        }
        let sc = s.clamp(self.grid[0], self.grid[n]);
        // interval i with grid[i] <= sc <= grid[i+1]; a knot belongs to
        // the interval starting there (so s = length uses the last one).
        let mut lo = 0usize;
        let mut hi = n;
        while lo + 1 < hi {
            let mid = (lo + hi) / 2;
            if self.grid[mid] <= sc {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let i = lo.min(n - 1);
        let x = self.x[i] + 2.0 * self.u[i] * (sc - self.grid[i]);
        m_sqrt(x.max(0.0))
    }

    /// Grid knots `s_0 = 0 < … < s_N = length`.
    pub fn grid(&self) -> &[f64] {
        &self.grid
    }

    /// Squared speeds `x_i` at the knots.
    pub fn squared_speeds(&self) -> &[f64] {
        &self.x
    }

    /// Path accelerations `u_i`, one per interval.
    pub fn accels(&self) -> &[f64] {
        &self.u
    }

    /// Binding constraint per interval.
    pub fn bindings(&self) -> &[Binding] {
        &self.bindings
    }

    /// The verify-and-refine report.
    pub fn report(&self) -> &PlanReport {
        &self.report
    }

    #[allow(dead_code)]
    fn _unused() -> Error {
        Error::ZeroSpeed
    }
}

// ---------------------------------------------------------------------------
// f64 math wrappers: std, or libm when built no_std (feedrate requires one)
// ---------------------------------------------------------------------------

#[cfg(feature = "std")]
fn m_sqrt(x: f64) -> f64 {
    x.sqrt()
}
#[cfg(all(not(feature = "std"), feature = "libm"))]
fn m_sqrt(x: f64) -> f64 {
    libm::Libm::<f64>::sqrt(x)
}
#[cfg(all(not(feature = "std"), not(feature = "libm")))]
fn m_sqrt(_x: f64) -> f64 {
    0.0
}

#[cfg(feature = "std")]
fn m_acos(x: f64) -> f64 {
    x.acos()
}
#[cfg(all(not(feature = "std"), feature = "libm"))]
fn m_acos(x: f64) -> f64 {
    libm::Libm::<f64>::acos(x)
}
#[cfg(all(not(feature = "std"), not(feature = "libm")))]
fn m_acos(_x: f64) -> f64 {
    0.0
}

#[cfg(feature = "std")]
fn m_ceil(x: f64) -> f64 {
    x.ceil()
}
#[cfg(all(not(feature = "std"), feature = "libm"))]
fn m_ceil(x: f64) -> f64 {
    libm::Libm::<f64>::ceil(x)
}
#[cfg(all(not(feature = "std"), not(feature = "libm")))]
fn m_ceil(x: f64) -> f64 {
    x
}

#[cfg(feature = "std")]
fn m_round(x: f64) -> f64 {
    x.round()
}
#[cfg(all(not(feature = "std"), feature = "libm"))]
fn m_round(x: f64) -> f64 {
    libm::Libm::<f64>::round(x)
}
#[cfg(all(not(feature = "std"), not(feature = "libm")))]
fn m_round(x: f64) -> f64 {
    x
}

// ---------------------------------------------------------------------------
// Planner helpers (spec §9): polynomial checks, the 2-D LP, grid, passes
// ---------------------------------------------------------------------------

/// Power-basis coefficients of a scalar polynomial given in Bernstein
/// form (degree ≤ 8).
fn bern_to_power_f64(bern: &[f64]) -> Vec<f64> {
    let n = bern.len() - 1;
    let mut out = alloc::vec![0.0_f64; n + 1];
    for (i, b) in bern.iter().enumerate() {
        for k in 0..=(n - i) {
            let j = i + k;
            let mut coeff =
                b * crate::bern::binom(n, i) as f64 * crate::bern::binom(n - i, k) as f64;
            if k % 2 == 1 {
                coeff = -coeff;
            }
            out[j] += coeff;
        }
    }
    out
}

fn poly_eval_f64(a: &[f64], t: f64) -> f64 {
    let mut v = 0.0_f64;
    for c in a.iter().rev() {
        v = v * t + c;
    }
    v
}

fn poly_deriv_f64(a: &[f64]) -> Vec<f64> {
    if a.len() <= 1 {
        return alloc::vec![0.0];
    }
    (1..a.len()).map(|i| a[i] * i as f64).collect()
}

/// `Error::ZeroSpeed` iff min σ ≤ 1e-12·max σ over [0, 1], with min and
/// max over the endpoints and the real roots of σ′ in (0, 1) (§9.2).
fn validate_sigma_coeffs(bern: &[f64]) -> Result<()> {
    let p = bern_to_power_f64(bern);
    let dp = poly_deriv_f64(&p);
    let roots = crate::planar::fpoly_roots_open_unit(&dp);
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    {
        let mut sample = |t: f64| {
            let v = poly_eval_f64(&p, t);
            lo = lo.min(v);
            hi = hi.max(v);
        };
        sample(0.0);
        sample(1.0);
        for t in roots {
            sample(t);
        }
    }
    if hi.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) || lo <= 1e-12 * hi {
        return Err(Error::ZeroSpeed);
    }
    Ok(())
}

/// One linear constraint row `a·u + b·x ≤ c` in the TOPP-RA variables
/// `u = s̈`, `x = ṡ²`, with the limit category it came from.
#[derive(Clone, Copy, Debug)]
struct Row {
    a: f64,
    b: f64,
    c: f64,
    tag: Option<Binding>,
}

/// Constraint rows at one geometry (spec §9.3): feed, x ≥ 0, per-axis
/// velocity, per-axis acceleration (both signs), tangential acceleration.
fn geometry_rows<const D: usize>(g: &PathGeometry<D>, limits: &Limits<D>) -> Vec<Row> {
    let mut rows = Vec::with_capacity(2 * D + 4);
    let f2 = limits.feed * limits.feed;
    rows.push(Row {
        a: 0.0,
        b: 1.0,
        c: f2,
        tag: Some(Binding::Feed),
    });
    rows.push(Row {
        a: 0.0,
        b: -1.0,
        c: 0.0,
        tag: None,
    });
    for j in 0..D {
        let v = limits.axis_velocity[j];
        if v.is_finite() {
            let tj = g.tangent[j];
            if tj != 0.0 {
                rows.push(Row {
                    a: 0.0,
                    b: tj * tj,
                    c: v * v,
                    tag: Some(Binding::AxisVelocity(j)),
                });
            }
        }
    }
    for j in 0..D {
        let a = limits.axis_accel[j];
        if a.is_finite() {
            let tj = g.tangent[j];
            let kj = g.curvature[j];
            rows.push(Row {
                a: tj,
                b: kj,
                c: a,
                tag: Some(Binding::AxisAccel(j)),
            });
            rows.push(Row {
                a: -tj,
                b: -kj,
                c: a,
                tag: Some(Binding::AxisAccel(j)),
            });
        }
    }
    if let Some(a) = limits.tangential_accel {
        rows.push(Row {
            a: 1.0,
            b: 0.0,
            c: a,
            tag: Some(Binding::TangentialAccel),
        });
        rows.push(Row {
            a: -1.0,
            b: 0.0,
            c: a,
            tag: Some(Binding::TangentialAccel),
        });
    }
    rows
}

/// Substitute `x_end = x_i + 2Δu` into rows written at the interval's
/// end geometry: `a u + b(x_i + 2Δu) ≤ c` → `(a + 2Δb)u + b x_i ≤ c`.
fn end_rows(rows: &[Row], delta: f64) -> Vec<Row> {
    rows.iter()
        .map(|r| Row {
            a: r.a + 2.0 * delta * r.b,
            b: r.b,
            c: r.c,
            tag: r.tag,
        })
        .collect()
}

/// Geometry at arc length `s`, choosing the one-sided limit at a joint:
/// `before` selects the earlier segment's end, otherwise the later
/// segment's start (matching §9.2's convention for joints).
fn geometry_at_s<const D: usize, P: FeedPath<D> + ?Sized>(
    path: &P,
    s: f64,
    before: bool,
    joints: &[Joint],
    total: f64,
) -> PathGeometry<D> {
    let tol = 1e-12 * total.max(1e-12);
    for j in joints {
        if (j.s - s).abs() <= tol {
            return path.geometry(if before { j.before } else { j.after });
        }
    }
    path.geometry(path.locate(s, None))
}

fn angle_between<const D: usize>(a: &[f64; D], b: &[f64; D]) -> f64 {
    let mut dot = 0.0_f64;
    for j in 0..D {
        dot += a[j] * b[j];
    }
    m_acos(dot.clamp(-1.0, 1.0))
}

/// Initial grid (spec §9.3): mandatory knots {0, L} ∪ joints ∪
/// grid_hints(); each piece is bisected until it is no longer than
/// L/min_intervals and its midpoint tangent turning is within
/// max_turn_step.
fn build_initial_grid<const D: usize, P: FeedPath<D> + ?Sized>(
    path: &P,
    options: &PlanOptions,
    joints: &[Joint],
    total: f64,
) -> Vec<f64> {
    let mut base = Vec::with_capacity(joints.len() + 4);
    base.push(0.0);
    base.push(total);
    for j in joints {
        if j.s > 0.0 && j.s < total {
            base.push(j.s);
        }
    }
    for h in path.grid_hints() {
        if h.is_finite() && h > 0.0 && h < total {
            base.push(h);
        }
    }
    base.sort_by(|a, b| a.partial_cmp(b).unwrap_or(core::cmp::Ordering::Equal));
    let tol = 1e-12 * total.max(1e-12);
    let mut knots = Vec::with_capacity(base.len());
    for s in base {
        if knots.last().map_or(true, |p: &f64| (s - *p).abs() > tol) {
            knots.push(s);
        }
    }
    let step = total / options.min_intervals as f64;
    let mut out = Vec::new();
    out.push(knots[0]);
    for w in knots.windows(2) {
        subdivide_piece(
            path,
            w[0],
            w[1],
            step,
            options.max_turn_step,
            joints,
            total,
            0,
            &mut out,
        );
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn subdivide_piece<const D: usize, P: FeedPath<D> + ?Sized>(
    path: &P,
    a: f64,
    b: f64,
    step: f64,
    max_turn: f64,
    joints: &[Joint],
    total: f64,
    depth: usize,
    out: &mut Vec<f64>,
) {
    let mid = 0.5 * (a + b);
    if !(mid > a && mid < b) || depth > 60 {
        out.push(b);
        return;
    }
    let ta = geometry_at_s(path, a, false, joints, total).tangent;
    let tm = geometry_at_s(path, mid, false, joints, total).tangent;
    let tb = geometry_at_s(path, b, true, joints, total).tangent;
    let turn = angle_between(&ta, &tm) + angle_between(&tm, &tb);
    if (b - a > step || turn > max_turn) && (b - a) > 1e-14 * total {
        subdivide_piece(path, a, mid, step, max_turn, joints, total, depth + 1, out);
        subdivide_piece(path, mid, b, step, max_turn, joints, total, depth + 1, out);
    } else {
        out.push(b);
    }
}

fn lp_feasible(r: &Row, u: f64, x: f64) -> bool {
    let lhs = r.a * u + r.b * x;
    let p_inf = u.abs().max(x.abs());
    let scale = r.c.abs() + (r.a.abs() + r.b.abs()) * p_inf + 1e-12;
    lhs <= r.c + 1e-9 * scale
}

/// Minimise (or maximise) `x` over the bounded 2-D polytope
/// `rows: a·u + b·x ≤ c` by vertex enumeration (spec §9.3).
fn lp_extreme_x(rows: &[Row], maximize: bool) -> Option<f64> {
    let n = rows.len();
    let mut best: Option<f64> = None;
    {
        let mut consider = |u: f64, x: f64| {
            if !(u.is_finite() && x.is_finite()) {
                return;
            }
            if !rows.iter().all(|r| lp_feasible(r, u, x)) {
                return;
            }
            match best {
                None => best = Some(x),
                Some(b) => {
                    if maximize {
                        if x > b {
                            best = Some(x);
                        }
                    } else if x < b {
                        best = Some(x);
                    }
                }
            }
        };
        consider(0.0, 0.0);
        for i in 0..n {
            for j in (i + 1)..n {
                let det = rows[i].a * rows[j].b - rows[j].a * rows[i].b;
                let ni = m_sqrt(rows[i].a * rows[i].a + rows[i].b * rows[i].b);
                let nj = m_sqrt(rows[j].a * rows[j].a + rows[j].b * rows[j].b);
                if det.abs() <= 1e-13 * ni * nj {
                    continue;
                }
                let u = (rows[i].c * rows[j].b - rows[j].c * rows[i].b) / det;
                let x = (rows[i].a * rows[j].c - rows[j].a * rows[i].c) / det;
                consider(u, x);
            }
        }
    }
    best
}

struct GridPlan {
    x: Vec<f64>,
    u: Vec<f64>,
    ksets: Vec<(f64, f64)>,
    corners: Vec<bool>,
    omega: Vec<Vec<Row>>,
}

#[allow(clippy::too_many_arguments)]
fn plan_on_grid<const D: usize, P: FeedPath<D> + ?Sized>(
    path: &P,
    limits: &Limits<D>,
    options: &PlanOptions,
    grid: &[f64],
    joints: &[Joint],
    total: f64,
    x_start: f64,
    x_end: f64,
) -> Result<GridPlan> {
    let n = grid.len() - 1;
    let mut omega: Vec<Vec<Row>> = Vec::with_capacity(n);
    for i in 0..n {
        let d = grid[i + 1] - grid[i];
        let g0 = geometry_at_s(path, grid[i], false, joints, total);
        let g1 = geometry_at_s(path, grid[i + 1], true, joints, total);
        let mut rows = geometry_rows(&g0, limits);
        rows.extend(end_rows(&geometry_rows(&g1, limits), d));
        omega.push(rows);
    }
    // Corner knots: a joint whose one-sided tangents turn by more than
    // corner_angle forces speed zero there (§9.3).
    let mut corners = alloc::vec![false; grid.len()];
    let tol_s = 1e-9 * total.max(1e-12);
    for j in joints {
        let tb = path.geometry(j.before).tangent;
        let ta = path.geometry(j.after).tangent;
        if angle_between(&tb, &ta) > options.corner_angle {
            if let Some(k) = grid.iter().position(|g| (g - j.s).abs() <= tol_s) {
                corners[k] = true;
            }
        }
    }
    // Backward pass: controllable sets K_i = [min x, max x].
    let mut ksets = alloc::vec![(0.0_f64, 0.0_f64); n + 1];
    ksets[n] = (x_end, x_end);
    for i in (0..n).rev() {
        let d = grid[i + 1] - grid[i];
        let (lo_n, hi_n) = ksets[i + 1];
        let mut rows = omega[i].clone();
        rows.push(Row {
            a: 2.0 * d,
            b: 1.0,
            c: hi_n,
            tag: None,
        });
        rows.push(Row {
            a: -2.0 * d,
            b: -1.0,
            c: -lo_n,
            tag: None,
        });
        let lo = lp_extreme_x(&rows, false).ok_or(Error::Infeasible {
            what: "controllable set is empty",
        })?;
        let hi = lp_extreme_x(&rows, true).ok_or(Error::Infeasible {
            what: "controllable set is empty",
        })?;
        let mut lo = lo.max(0.0);
        let mut hi = hi.max(lo);
        if corners[i] {
            let t = 1e-9 * (hi + 1.0);
            if lo > t {
                return Err(Error::Infeasible {
                    what: "corner knot cannot stop",
                });
            }
            lo = 0.0;
            hi = 0.0;
        }
        ksets[i] = (lo, hi);
    }
    // Forward pass: greedy maximum u on each interval.
    let mut x = alloc::vec![0.0_f64; n + 1];
    let mut u = alloc::vec![0.0_f64; n];
    x[0] = x_start;
    let (lo0, hi0) = ksets[0];
    let t0 = 1e-9 * (hi0.abs().max(lo0.abs()) + 1.0);
    if x[0] < lo0 - t0 || x[0] > hi0 + t0 {
        return Err(Error::Infeasible {
            what: "start speed is outside the feasible speed set",
        });
    }
    for i in 0..n {
        let d = grid[i + 1] - grid[i];
        let xi = x[i];
        let (lo_n, hi_n) = ksets[i + 1];
        let mut umin = f64::NEG_INFINITY;
        let mut umax = f64::INFINITY;
        for r in &omega[i] {
            let rhs = r.c - r.b * xi;
            if r.a > 0.0 {
                umax = umax.min(rhs / r.a);
            } else if r.a < 0.0 {
                umin = umin.max(rhs / r.a);
            } else {
                let tol = 1e-9 * (r.c.abs() + r.b.abs() * xi.abs() + 1e-12);
                if r.b * xi > r.c + tol {
                    return Err(Error::Infeasible {
                        what: "constraint is violated at a grid knot",
                    });
                }
            }
        }
        umax = umax.min((hi_n - xi) / (2.0 * d));
        umin = umin.max((lo_n - xi) / (2.0 * d));
        let scale = umax.abs().max(umin.abs()).max(1.0);
        if umin > umax + 1e-9 * scale {
            return Err(Error::Infeasible {
                what: "no feasible acceleration on a grid interval",
            });
        }
        let ui = umax;
        u[i] = ui;
        let xn = xi + 2.0 * d * ui;
        let lo_cl = lo_n.min(hi_n);
        let hi_cl = hi_n.max(lo_n);
        x[i + 1] = xn.clamp(lo_cl, hi_cl).max(0.0);
    }
    Ok(GridPlan {
        x,
        u,
        ksets,
        corners,
        omega,
    })
}

#[allow(clippy::too_many_arguments)]
fn verify_interval<const D: usize, P: FeedPath<D> + ?Sized>(
    path: &P,
    limits: &Limits<D>,
    options: &PlanOptions,
    grid: &[f64],
    x: &[f64],
    u: &[f64],
    i: usize,
    joints: &[Joint],
    total: f64,
) -> (f64, f64) {
    let subs = options.verify_subsamples;
    let a = grid[i];
    let b = grid[i + 1];
    let d = b - a;
    let ui = u[i];
    let xi = x[i];
    let mut worst_v = 0.0_f64;
    let mut worst_a = 0.0_f64;
    for k in 0..=subs {
        let frac = k as f64 / subs as f64;
        let s = if k == subs { b } else { a + frac * d };
        let geom = if k == 0 {
            geometry_at_s(path, s, false, joints, total)
        } else if k == subs {
            geometry_at_s(path, s, true, joints, total)
        } else {
            path.geometry(path.locate(s, None))
        };
        let x_at = (xi + 2.0 * ui * (s - a)).max(0.0);
        let v = m_sqrt(x_at);
        let mut rv = v / limits.feed;
        for j in 0..D {
            let vj = limits.axis_velocity[j];
            if vj.is_finite() {
                let r = geom.tangent[j].abs() * v / vj;
                if r > rv {
                    rv = r;
                }
            }
        }
        let mut ra = 0.0_f64;
        if let Some(at) = limits.tangential_accel {
            let r = ui.abs() / at;
            if r > ra {
                ra = r;
            }
        }
        for j in 0..D {
            let aj = limits.axis_accel[j];
            if aj.is_finite() {
                let val = (geom.tangent[j] * ui + geom.curvature[j] * x_at).abs() / aj;
                if val > ra {
                    ra = val;
                }
            }
        }
        if rv > worst_v {
            worst_v = rv;
        }
        if ra > worst_a {
            worst_a = ra;
        }
    }
    (worst_v, worst_a)
}

/// Binding of an interval (spec §9.4): downstream/deceleration first,
/// then the first active own row in the order Feed, AxisVelocity(j
/// ascending), TangentialAccel, AxisAccel(j ascending); none active is
/// Downstream.
fn binding_for_interval<const D: usize>(
    rows: &[Row],
    u: f64,
    x: f64,
    d: f64,
    k_next: (f64, f64),
    next_is_corner: bool,
) -> Binding {
    let x_end = x + 2.0 * d * u;
    let active =
        |lhs: f64, rhs: f64| -> bool { (rhs - lhs) <= 1e-9 * (rhs.abs() + lhs.abs() + 1e-12) };
    if u < 0.0 && active(x_end, k_next.1) {
        return if next_is_corner {
            Binding::Stop
        } else {
            Binding::Downstream
        };
    }
    let any_active = |tag: Binding| -> bool {
        rows.iter()
            .any(|r| r.tag == Some(tag) && active(r.a * u + r.b * x, r.c))
    };
    if any_active(Binding::Feed) {
        return Binding::Feed;
    }
    for j in 0..D {
        if any_active(Binding::AxisVelocity(j)) {
            return Binding::AxisVelocity(j);
        }
    }
    if any_active(Binding::TangentialAccel) {
        return Binding::TangentialAccel;
    }
    for j in 0..D {
        if any_active(Binding::AxisAccel(j)) {
            return Binding::AxisAccel(j);
        }
    }
    Binding::Downstream
}

/// One interpolator output sample.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sample<const D: usize> {
    /// Sample index k (0-based).
    pub index: u64,
    /// `t_k = min(k·period, duration)` — computed from k, never
    /// accumulated.
    pub t: f64,
    /// Commanded arc length `S_k = s(t_k)`.
    pub s: f64,
    /// Path speed at `t_k`.
    pub speed: f64,
    /// Path acceleration at `t_k`.
    pub accel: f64,
    /// Where `S_k` lies on the path.
    pub location: Location,
    /// The point.
    pub point: [f64; D],
    /// Velocity vector `T·ṡ`.
    pub velocity: [f64; D],
    /// Acceleration vector `T·s̈ + K·ṡ²`.
    pub acceleration: [f64; D],
}

/// Fixed-period sampler: yields samples `k = 0, 1, …, n` with
/// `n = ⌈duration / period⌉` (a quotient within 1e-12 relative of an
/// integer counts as that integer), the last at `t = duration`,
/// `s = length` (spec §10.2). Allocation-free per sample.
pub struct Interpolator<'a, P: ?Sized, const D: usize> {
    path: &'a P,
    profile: &'a Profile,
    period: f64,
    next: u64,
    last: u64,
    hint: Option<Location>,
}

impl<'a, P, const D: usize> Interpolator<'a, P, D>
where
    P: FeedPath<D> + ?Sized,
{
    /// A sampler over `profile` along `path`. [`Error::InvalidInput`]
    /// unless `period` is finite and > 0 and `profile.length()` equals
    /// `path.length()` within 1e-9 relative.
    pub fn new(path: &'a P, profile: &'a Profile, period: f64) -> Result<Self> {
        if !(period.is_finite() && period > 0.0) {
            return Err(Error::InvalidInput {
                what: "interpolator period must be finite and > 0",
            });
        }
        let len = path.length();
        if !matches!(
            (profile.length() - len).abs().partial_cmp(&(1e-9 * len)),
            Some(core::cmp::Ordering::Less | core::cmp::Ordering::Equal)
        ) {
            return Err(Error::InvalidInput {
                what: "profile length does not match path length",
            });
        }
        let q = profile.duration() / period;
        let rq = m_round(q);
        let n = if (q - rq).abs() <= 1e-12 * q.max(1.0) {
            rq.max(0.0) as u64
        } else {
            m_ceil(q).max(0.0) as u64
        };
        Ok(Interpolator {
            path,
            profile,
            period,
            next: 0,
            last: n,
            hint: None,
        })
    }

    /// Total number of samples, `n + 1`.
    pub fn sample_count(&self) -> u64 {
        self.last + 1
    }
}

impl<'a, P, const D: usize> Iterator for Interpolator<'a, P, D>
where
    P: FeedPath<D> + ?Sized,
{
    type Item = Sample<D>;
    fn next(&mut self) -> Option<Sample<D>> {
        if self.next > self.last {
            return None;
        }
        let k = self.next;
        self.next += 1;
        let t_k = (k as f64 * self.period).min(self.profile.duration());
        let st = self.profile.state_at(t_k);
        let loc = self.path.locate(st.s, self.hint);
        self.hint = Some(loc);
        let geom = self.path.geometry(loc);
        let mut velocity = [0.0_f64; D];
        let mut acceleration = [0.0_f64; D];
        for j in 0..D {
            velocity[j] = geom.tangent[j] * st.speed;
            acceleration[j] = geom.tangent[j] * st.accel + geom.curvature[j] * st.speed * st.speed;
        }
        Some(Sample {
            index: k,
            t: t_k,
            s: st.s,
            speed: st.speed,
            accel: st.accel,
            location: loc,
            point: geom.point,
            velocity,
            acceleration,
        })
    }
}

// FeedPath implementations (spec §9.2).
mod impls {
    use super::*;
    use crate::curve::PhCurve;
    use crate::geom::{Vec2, Vec3};
    use crate::planar::{PlanarPhCubic, PlanarPhQuintic};
    use crate::scalar::Float;
    use crate::spatial::SpatialPhQuintic;
    use crate::spline::PhSpline;

    fn sigma_f64<S: Float, C: PhCurve<S = S>>(c: &C) -> Vec<f64> {
        c.speed_poly().coeffs().iter().map(|v| v.to_f64()).collect()
    }

    fn curve_validate<S: Float, C: PhCurve<S = S>>(c: &C) -> Result<()> {
        validate_sigma_coeffs(&sigma_f64(c))
    }

    fn curve_length<S: Float, C: PhCurve<S = S>>(c: &C) -> f64 {
        c.total_arc_length().to_f64()
    }

    fn curve_locate<S: Float, C: PhCurve<S = S>>(c: &C, s: f64) -> Location {
        let total = c.total_arc_length().to_f64();
        let sc = s.clamp(0.0, total);
        let param = if sc <= 0.0 {
            0.0
        } else if sc >= total {
            1.0
        } else {
            c.param_at_arclength(S::from_f64(sc))
                .map(|v| v.to_f64())
                .unwrap_or(0.5)
        };
        Location { segment: 0, param }
    }

    fn curve_arc_length_at<S: Float, C: PhCurve<S = S>>(c: &C, at: Location) -> f64 {
        c.arc_length(S::from_f64(at.param)).to_f64()
    }

    fn planar_geometry<S, C>(c: &C, param: f64) -> PathGeometry<2>
    where
        S: Float,
        C: PhCurve<S = S, Point = Vec2<S>>,
    {
        let t = S::from_f64(param);
        let p = c.point(t.clone());
        let d1 = c.deriv(t.clone());
        let d2 = c.deriv2(t.clone());
        let sg = c.speed(t).to_f64();
        let d1a = [d1.x.to_f64(), d1.y.to_f64()];
        let d2a = [d2.x.to_f64(), d2.y.to_f64()];
        let s2 = sg * sg;
        let s4 = s2 * s2;
        let dot = d1a[0] * d2a[0] + d1a[1] * d2a[1];
        PathGeometry {
            point: [p.x.to_f64(), p.y.to_f64()],
            tangent: [d1a[0] / sg, d1a[1] / sg],
            curvature: [
                (s2 * d2a[0] - dot * d1a[0]) / s4,
                (s2 * d2a[1] - dot * d1a[1]) / s4,
            ],
        }
    }

    fn spatial_geometry<S, C>(c: &C, param: f64) -> PathGeometry<3>
    where
        S: Float,
        C: PhCurve<S = S, Point = Vec3<S>>,
    {
        let t = S::from_f64(param);
        let p = c.point(t.clone());
        let d1 = c.deriv(t.clone());
        let d2 = c.deriv2(t.clone());
        let sg = c.speed(t).to_f64();
        let d1a = [d1.x.to_f64(), d1.y.to_f64(), d1.z.to_f64()];
        let d2a = [d2.x.to_f64(), d2.y.to_f64(), d2.z.to_f64()];
        let s2 = sg * sg;
        let s4 = s2 * s2;
        let dot = d1a[0] * d2a[0] + d1a[1] * d2a[1] + d1a[2] * d2a[2];
        let mut tangent = [0.0_f64; 3];
        let mut curvature = [0.0_f64; 3];
        for j in 0..3 {
            tangent[j] = d1a[j] / sg;
            curvature[j] = (s2 * d2a[j] - dot * d1a[j]) / s4;
        }
        PathGeometry {
            point: [p.x.to_f64(), p.y.to_f64(), p.z.to_f64()],
            tangent,
            curvature,
        }
    }

    fn spline_locate<C: PhCurve>(sp: &PhSpline<C>, s: f64, _hint: Option<Location>) -> Location
    where
        C::S: Float,
    {
        let total = sp.total_arc_length().to_f64();
        let sc = s.clamp(0.0, total);
        let n = sp.segments().len();
        if n == 0 {
            return Location {
                segment: 0,
                param: 0.0,
            };
        }
        if sc <= 0.0 {
            return Location {
                segment: 0,
                param: 0.0,
            };
        }
        if sc >= total {
            return Location {
                segment: n - 1,
                param: 1.0,
            };
        }
        let cum = sp.cumulative_lengths();
        let mut lo = 0usize;
        let mut hi = n;
        while lo + 1 < hi {
            let mid = (lo + hi) / 2;
            if cum[mid].to_f64() <= sc {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let k = lo.min(n - 1);
        let c0 = cum[k].to_f64();
        let c1 = cum[k + 1].to_f64();
        let seg_len = c1 - c0;
        let local = (sc - c0).clamp(0.0, seg_len.max(0.0));
        let param = if local <= 0.0 {
            0.0
        } else if local >= seg_len {
            1.0
        } else {
            sp.segments()[k]
                .param_at_arclength(C::S::from_f64(local))
                .map(|v| v.to_f64())
                .unwrap_or(0.5)
        };
        Location { segment: k, param }
    }

    fn spline_arc_length_at<C: PhCurve>(sp: &PhSpline<C>, at: Location) -> f64
    where
        C::S: Float,
    {
        let cum = sp.cumulative_lengths();
        let seg = &sp.segments()[at.segment];
        cum[at.segment].to_f64() + seg.arc_length(C::S::from_f64(at.param)).to_f64()
    }

    fn spline_joints<C: PhCurve>(sp: &PhSpline<C>) -> Vec<Joint>
    where
        C::S: Float,
    {
        let cum = sp.cumulative_lengths();
        let n = sp.segments().len();
        let mut out = Vec::new();
        for (k, cum_k) in cum.iter().enumerate().take(n).skip(1) {
            out.push(Joint {
                s: cum_k.to_f64(),
                before: Location {
                    segment: k - 1,
                    param: 1.0,
                },
                after: Location {
                    segment: k,
                    param: 0.0,
                },
            });
        }
        out
    }

    impl<S: Float> FeedPath<2> for PlanarPhQuintic<S> {
        fn length(&self) -> f64 {
            curve_length(self)
        }
        fn validate(&self) -> Result<()> {
            curve_validate(self)
        }
        fn locate(&self, s: f64, _hint: Option<Location>) -> Location {
            curve_locate(self, s)
        }
        fn arc_length_at(&self, at: Location) -> f64 {
            curve_arc_length_at(self, at)
        }
        fn geometry(&self, at: Location) -> PathGeometry<2> {
            planar_geometry(self, at.param)
        }
        fn grid_hints(&self) -> Vec<f64> {
            self.curvature_extrema()
                .into_iter()
                .map(|t| self.arc_length(t).to_f64())
                .collect()
        }
    }

    impl<S: Float> FeedPath<2> for PlanarPhCubic<S> {
        fn length(&self) -> f64 {
            curve_length(self)
        }
        fn validate(&self) -> Result<()> {
            curve_validate(self)
        }
        fn locate(&self, s: f64, _hint: Option<Location>) -> Location {
            curve_locate(self, s)
        }
        fn arc_length_at(&self, at: Location) -> f64 {
            curve_arc_length_at(self, at)
        }
        fn geometry(&self, at: Location) -> PathGeometry<2> {
            planar_geometry(self, at.param)
        }
    }

    impl<S: Float> FeedPath<3> for SpatialPhQuintic<S> {
        fn length(&self) -> f64 {
            curve_length(self)
        }
        fn validate(&self) -> Result<()> {
            curve_validate(self)
        }
        fn locate(&self, s: f64, _hint: Option<Location>) -> Location {
            curve_locate(self, s)
        }
        fn arc_length_at(&self, at: Location) -> f64 {
            curve_arc_length_at(self, at)
        }
        fn geometry(&self, at: Location) -> PathGeometry<3> {
            spatial_geometry(self, at.param)
        }
    }

    impl<S: Float> FeedPath<2> for PhSpline<PlanarPhQuintic<S>> {
        fn length(&self) -> f64 {
            self.total_arc_length().to_f64()
        }
        fn validate(&self) -> Result<()> {
            for seg in self.segments() {
                FeedPath::<2>::validate(seg)?;
            }
            Ok(())
        }
        fn locate(&self, s: f64, hint: Option<Location>) -> Location {
            spline_locate(self, s, hint)
        }
        fn arc_length_at(&self, at: Location) -> f64 {
            spline_arc_length_at(self, at)
        }
        fn geometry(&self, at: Location) -> PathGeometry<2> {
            let seg = &self.segments()[at.segment];
            FeedPath::<2>::geometry(
                seg,
                Location {
                    segment: 0,
                    param: at.param,
                },
            )
        }
        fn joints(&self) -> Vec<Joint> {
            spline_joints(self)
        }
        fn grid_hints(&self) -> Vec<f64> {
            let cum = self.cumulative_lengths();
            let mut out = Vec::new();
            for (k, seg) in self.segments().iter().enumerate() {
                let base = cum[k].to_f64();
                for t in seg.curvature_extrema() {
                    out.push(base + seg.arc_length(t).to_f64());
                }
            }
            out
        }
    }

    impl<S: Float> FeedPath<3> for PhSpline<SpatialPhQuintic<S>> {
        fn length(&self) -> f64 {
            self.total_arc_length().to_f64()
        }
        fn validate(&self) -> Result<()> {
            for seg in self.segments() {
                FeedPath::<3>::validate(seg)?;
            }
            Ok(())
        }
        fn locate(&self, s: f64, hint: Option<Location>) -> Location {
            spline_locate(self, s, hint)
        }
        fn arc_length_at(&self, at: Location) -> f64 {
            spline_arc_length_at(self, at)
        }
        fn geometry(&self, at: Location) -> PathGeometry<3> {
            let seg = &self.segments()[at.segment];
            FeedPath::<3>::geometry(
                seg,
                Location {
                    segment: 0,
                    param: at.param,
                },
            )
        }
        fn joints(&self) -> Vec<Joint> {
            spline_joints(self)
        }
    }
}
