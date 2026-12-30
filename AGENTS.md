# AGENTS.md — using `pythagorean-hodograph` without a tutor

Written for an AI agent (or a human's agent) picking up this crate
cold. Everything here is backed by a doc-test or an example that
runs in CI; if this file and the code ever disagree, the code and
its tests win — file the disagreement as a documentation bug.

## What this crate is for

Use it when you need a curve whose **arc length is a polynomial**:
pacing motion along a path (feedrates, march/convoy pacing,
camera moves), evenly spaced stations on a route, offset curves
(v0.2), frames along a spatial path, or a *proof* that a given
Bézier curve is or is not PH (feature `exact`).

Do not use it for general spline fitting (use a B-spline crate),
for G² interpolation (v0.3+), or for closed spatial loops with
exact frames (rational PH, v0.4).

## Decision tree

**Which curve type?**

| Your problem | Type |
|---|---|
| Planar path, endpoints + end derivatives given | `PlanarPhQuintic::hermite_c1` |
| Planar path, must be a cubic / data may not fit a cubic | `PlanarPhCubic::hermite_c1_candidates` — read residuals; an empty filtered set is a *correct* answer (generic cubic Hermite data are incompatible) |
| Planar path from a known pre-image | `PlanarPhQuintic::from_preimage` / `PlanarPhCubic::from_preimage` |
| Planar curve given as control points; is it PH? recover it | floats: `PlanarPhQuintic::from_control_points(ctrl, tol)`; rationals: `from_control_points_exact` (feature `exact`) |
| Spatial path, endpoints + end derivatives | `SpatialPhQuintic::hermite_c1` |
| Spatial path + a frame along it | same + `erf(t)` / `erf_unnormalized(t)` |
| Many points, one path | `PhSpline::catmull_rom_planar` / `catmull_rom_spatial`, or `PhSpline::hermite_*` with derivative data |
| Is this Bézier curve PH? (proof, not estimate) | `exact::verify_ph_planar` / `verify_ph_spatial` |

**Spline signatures and imports.** `PhSpline::catmull_rom_planar(points: &[Vec2<S>]) -> Result<PhSpline<PlanarPhQuintic<S>>>` (spatial: `&[Vec3<S>]` → `PhSpline<SpatialPhQuintic<S>>`). `PhSpline` does **not** implement `PhCurve` — its `point` / `total_arc_length` / `param_at_arclength` are inherent methods, so **no trait import** is needed for splines (unlike single curves, where `use pythagorean_hodograph::PhCurve;` is required). Waypoint input: at least 2 points, no duplicate consecutive points (see the failure table).

**Which branch of a SolutionSet?**

Hermite solvers return *all* branches (4 for quintics, 2 sign
candidates for cubics) because the choice is a modelling decision:

- Default: `SelectionPolicy::MinBendingJ` — smallest ∫|r″|², the
  exact-selection functional (DECISIONS D2). This is the sane
  default for toolpaths and routes.
- `MinBendingEnergy` — the classical ∫κ² ds, computed by
  quadrature; use when comparing against literature values.
- `MinArcLength` / `MaxArcLength` — when length itself is the
  criterion (shortest path vs. deliberate slack).
- Branch *indices* are stable across runs: planar index =
  2·(w₂ sign) + (quadratic root); spatial = 2·(A₀ sign) + (A₂ sign).
  If you record a choice, record the index and the policy.

**Exact vs float — when is each *required*?**

- Floats (`f64`; `f32` if you must) suffice for: Hermite solves,
  evaluation, inversion, frames, splines — anything whose answer
  is a number you will use once.
- Exact (`Rational`, feature `exact`) is *required* when the
  answer is a **claim**: "this curve is PH", "this bracket
  contains the true parameter", "these two arc lengths are
  equal". Floats cannot make those claims; they can only fail to
  refute them.
- Exact is *impossible* (by design) for: Hermite solves (square
  roots of end derivatives need not exist in ℚ(i)) — the type
  system enforces this: Hermite constructors require `S: Float`,
  and `Rational` is not `Float`. If your exact data must be
  Hermite-interpolated, interpolate in f64, then verify the result
  exactly via control points (recipe 3).
- Rule of thumb: **construct in float, certify in exact** when both
  are in play.

## Failure modes and remedies

| Symptom | Cause | Remedy |
|---|---|---|
| `Error::ZeroDerivative` | Hermite data has a zero end derivative; a PH curve's σ would vanish there and the pre-image construction divides by it | Give the endpoint a direction (even a small one), or split the path so the stop is a waypoint, not a Hermite derivative |
| `Error::ZeroDerivative` from a `catmull_rom_*` factory | A derived Catmull-Rom derivative is zero: duplicate consecutive waypoints, or a path that exactly backtracks so a station's two neighbours coincide | Deduplicate the waypoint list; nudge exact backtracks apart |
| `Error::ZeroPreimage` | `from_preimage` with all-zero coefficients, or `verify_ph_*` on a constant curve | The input is a point, not a curve |
| `Error::NotPh` from `from_control_points` | The control points are not (within tol) a PH curve — *or*, spatial only, the curve is PH but in a foreign pre-image gauge (DECISIONS D8) | Planar: believe it, or loosen `tol`. Spatial: if the curve came from another solver's Hermite output, that is expected; reconstruct via *its* solver or wait for 0.3 identification |
| `Error::NoPreimage` from `from_control_points_exact` | The hodograph is `c·w²` with `c` not a square in ℚ(i) — e.g. control points scaled by `1/2` — so no pre-image in ℚ(i)[ξ] exists | The curve is still PH, and its arc length and planar offset are rational all the same; ask `exact::has_rational_preimage` before you reconstruct |
| `Error::ArclengthOutOfRange` | `param_at_arclength(s)` with s outside [0, total] | Clamp at your call site if rounding is the cause (spline joints already absorb one-ulp overshoot internally); otherwise the request is genuinely past the end |
| Cubic Hermite returns an empty set | Generic data are incompatible with PH cubics (4 dof vs 6 conditions) | Use quintics, or read `hermite_c1_candidates` residuals to see *how* incompatible |
| Bending energy is huge / branch looks cuspy | A branch has σ ≈ 0 inside (a cusp): energy density ∝ σ⁻⁵ | That branch is genuinely bad for motion; MinBendingJ already avoids it. Do not "fix" by clamping σ |
| Exact verification is slow | Rational coefficients grew (bit-length budget is reported via `Error::BudgetExceeded` in reconstruction paths) | Reduce input denominators (scale the data to integers / small rationals); degrees here are ≤ 8, so growth comes from the data, not the algorithm |
| Frames flip between spline segments | You built segments yourself without sign alignment | Use the `PhSpline` factories (they align), or flip with `with_sign_flipped_preimage` when consecutive pre-images have negative dot product |

## Recipes (copyable)

### 1. Stations along a spatial toolpath

See `examples/hermite_toolpath.rs` (runs in CI). Skeleton:

```rust
use pythagorean_hodograph::{PhSpline, SelectionPolicy, Vec3};
let data = [(p0, d0), (p1, d1), (p2, d2)]; // (Vec3, Vec3) pairs
let spline = PhSpline::hermite_spatial(&data, SelectionPolicy::MinBendingJ)?;
let total = spline.total_arc_length();
let u = spline.param_at_arclength(0.5 * total)?; // parameter at half length
let station = spline.point(u);
```

### 1b. Planar spline through waypoints, point at a fraction of the route

```rust
use pythagorean_hodograph::{PhSpline, Vec2};

let waypoints = [
    Vec2::new(0.0, 0.0), Vec2::new(300.0, 80.0),
    Vec2::new(650.0, 40.0), Vec2::new(1000.0, 200.0),
];
let route = PhSpline::catmull_rom_planar(&waypoints).unwrap();
let total = route.total_arc_length();
let u = route.param_at_arclength(0.6 * total).unwrap(); // u is NOT the fraction
let p = route.point(u);                                  // point at 60% of the route
```

(This is the cold-agent test's task shape — see `docs/COLD-AGENT-TEST.md` and `examples/cold_agent_task.rs`.)

### 2. Pacing along a route (the march pattern)

See `examples/march_route.rs`. Head/tail of a column are two
inversions of the same spline at `s` and `s − column_length`.

### 3. Construct in float, certify in exact

```rust
use pythagorean_hodograph::{PlanarPhQuintic, Vec2};
// 1. Solve in f64.
let c = PlanarPhQuintic::<f64>::hermite_c1_best(
    Vec2::new(0.0, 0.0), Vec2::new(0.2, 1.0),
    Vec2::new(1.0, 0.3), Vec2::new(0.2, -1.0),
    pythagorean_hodograph::SelectionPolicy::MinBendingJ)?;
// 2. If the data were rational and the construction must be
//    *proven*, rebuild the same curve over Rational from a
//    pre-image (or verify rational control points directly with
//    exact::verify_ph_planar) — battery B12 shows the pattern.
let _ = c;
```

### 4. Certify a supplier's curve

```rust
// feature = "exact"
use pythagorean_hodograph::exact::{verify_ph_planar, PhVerdict};
match verify_ph_planar(&control_points)? {
    PhVerdict::Ph { sigma } => {
        // Do not trust the verdict: square sigma and compare
        // against ||r'||^2 yourself. sigma is the certificate.
    }
    PhVerdict::NotPh => { /* reject the part */ }
}
```

### 5. Migrate from `pythagorean-hodographs` 0.5.4

Enable feature `compat`: `compat::Curve3`, `compat::Frame`,
`compat::QuinticPHCurve`, `compat::Spline` mirror the incumbent's
API over glam f32. Three deliberate differences are listed at the
top of the `compat` module docs (branch selection, Catmull-Rom
endpoint coverage, frame continuity method). Note the incumbent's
`arc_length(0) ≠ 0` defect is *not* replicated.

## Invariants you can rely on

- `speed_poly()` is the load-bearing accessor: σ in Bernstein
  form; `speed(t) = speed_poly().eval(t)`, arc length its
  integral. If you implement `PhCurve` yourself, everything else
  follows.
- Arc length is additive and exact over ℚ: `arc_length(1)` is
  `total_arc_length()`; both are the same polynomial integral.
- `from_preimage` never normalises your pre-image away: what you
  put in is what `preimage()` returns (up to the stored Bernstein
  form).
- Errors are typed (`Error` enum, `#[non_exhaustive]`); the crate
  does not panic on user data. (It *does* panic on capacity
  misuse of the public `Bern` type — that is a programming error,
  not data.)
- Branch indices and SolutionSet ordering are stable within a
  major version.

## Where the bodies are buried

`DECISIONS.md` — read D2 (why selection uses J, not the classical
energy) and D8 (the spatial gauge caveat) before building on
either. `docs/PREREG.md` — what the test battery promised, so you
can tell a bug from a documented limit.
