# pythagorean-hodograph

Pythagorean-hodograph curves with **certified exactness**: planar and
spatial PH curves from public pre-images, all Hermite branches
returned, exact arc length over the rationals, exact planar
offsets, and a PH verifier that *decides* — over ℚ, no tolerances —
whether a cubic or quintic Bézier curve is PH at all.

```toml
[dependencies]
pythagorean-hodograph = "0.2"                                        # f32/f64
# pythagorean-hodograph = { version = "0.2", features = ["exact"] }  # exact rationals
```

## What is a PH curve?

A polynomial curve `r(ξ)` is **Pythagorean-hodograph** if its
derivative (its *hodograph*) satisfies

```
‖r′(ξ)‖² = σ(ξ)²
```

for a polynomial `σ`, the curve's speed. Most curves fail this:
for a generic Bézier curve, `‖r′‖` is the square root of a
polynomial, and arc length is an elliptic-flavoured integral you
can only quadrature. For a PH curve, arc length `s(ξ) = ∫₀^ξ σ` is
a **polynomial** — exact, differentiable, invertible by
root-finding on a polynomial. That one fact is why PH curves show
up wherever motion along a path must be *paced*, not just drawn:
CNC feedrate control, robot and vehicle trajectories, animation
along a route, offset curves in CAD/CAM.

PH curves are built from a **pre-image**: a polynomial whose square
is the hodograph.

- **Planar:** `r′ = w²` for a complex polynomial `w ∈ ℂ[ξ]`.
  Quintics come from quadratic `w`; cubics from linear `w`.
- **Spatial:** `r′ = A·i·A*` (the Hopf map) for a quaternion
  polynomial `A ∈ ℍ[ξ]`. The same `A` gives the Euler–Rodrigues
  frame for free: `(A·i·A*, A·j·A*, A·k·A*) / σ` is an orthonormal
  frame with the tangent as its first leg.

## Why this crate, when `pythagorean-hodographs` exists?

The incumbent crate (0.5.4) is a 378-line f32 spatial-spline
interpolator. Its segment constructor and its pre-image are
private; it returns one Hermite branch chosen by a 25-point Riemann
sum; it has no planar curves, no exactness, no identification. This
crate is the workbench version of the same mathematics:

- **The pre-image is the API.** Construct from it, read it back,
  convert control points ⇄ pre-image in both directions (planar:
  closed-form, including over ℚ; spatial: see the gauge note in
  `DECISIONS.md` D8).
- **All branches, returned.** C¹ Hermite interpolation by PH
  quintics has a four-fold branch family. `hermite_c1` returns the
  whole `SolutionSet` with per-branch arc length, bending
  functionals and (for cubics) residuals, plus `SelectionPolicy`
  for the classical single-answer call. Nothing is hidden.
- **Certified exactness** (feature `exact`). Over `Rational`:
  arc length is an exact fraction; `verify_ph` decides PH-ness of
  rational Bézier data by Yun's squarefree test and returns σ as a
  checkable certificate; float arc-length inversions can be
  certified after the fact by exact rational brackets.
- **Exact planar offsets** (0.2). `offset(d)` returns the planar
  offset as an exact rational Bézier curve (`RationalBezier2`):
  field operations only, exact over `Rational`.
- **A three-level scalar hierarchy.** `Field` ⊂ `Real` ⊂ `Float`.
  `Rational` implements the first two only, so code paths that
  would need an irrational operation *fail to compile* over ℚ
  instead of silently rounding. `f32` and `f64` implement all three.
- **Honest frames.** The Euler–Rodrigues frame is a polynomial in
  the pre-image — no square roots, exact over ℚ in unnormalised
  form. Spline frame continuity is achieved by pre-image sign
  alignment, which provably does not change segment geometry
  (the incumbent's quaternion-multiply fix-up does; see the
  `compat` module docs).
- **Zero required dependencies**, `no_std`-capable, own vector and
  quaternion types (glam lives at the boundary, behind `compat`).

## Feature flags

| feature | what it adds |
|---|---|
| `std` (default) | the usual; the crate is `no_std`-capable without it (splines and the exact backend need `alloc`) |
| `exact` | the `Rational` scalar and the `exact` module: PH verification over ℚ, exact planar reconstruction, exact arc length and exact rational Bézier offsets |
| `feedrate` | feedrate planning and real-time interpolation (needs `std` or `libm` for the square root) |
| `libm` | float square roots in `no_std` builds |
| `compat` | the incumbent-compatible API and glam 0.24 interop |
| `glam-034` | glam 0.34 conversions (needs Rust 1.85) |
| `mint` | mint 0.5 conversions (version-independent interop) |
| `serde` | serde for the core types (`Rational` serialises as the string `"n/d"`) |

No feature is required: the crate has **no required dependencies**.

## A taste

```rust
use pythagorean_hodograph::{PlanarPhQuintic, Cx, Vec2, PhCurve};

let curve = PlanarPhQuintic::<f64>::from_preimage(
    Vec2::new(0.0, 0.0),
    [Cx::new(1.0, 0.0), Cx::new(0.0, 1.0), Cx::new(-1.0, 0.0)],
).unwrap();

// Arc length is a polynomial integral: this is exactly 7/15.
assert!((curve.total_arc_length() - 7.0 / 15.0).abs() < 1e-12);
// Invert it: the parameter at arc length 0.2.
let t = curve.param_at_arclength(0.2).unwrap();
assert!((curve.arc_length(t) - 0.2).abs() < 1e-9);
```

The `examples/` directory has six narrated programmes:
`planar_branches` (what a SolutionSet is), `hermite_toolpath`
(spatial spline + stations), `arclength_inversion`,
`certify_curve` (the exact verifier), `march_route` (pacing a
column along a route), and `cold_agent_task` (a cold-agent
walk-through).

**Reading this crate as an agent?** Start with `AGENTS.md` — the
decision tree, failure-mode table and copyable recipes — and
`docs/READING-ORDER.md` (both in the GitHub repository; the
published package carries `AGENTS.md` but not the `docs/` tree).

## Honest limits (v0.2)

- Hermite solves are float-only. Over ℚ you construct from
  pre-images, verify, and reconstruct planar curves exactly
  (`from_control_points_exact`). That reconstruction needs the
  *hodograph* to be a square in ℚ(i): it refuses with
  `NoPreimage` when the leading hodograph coefficient is not an
  exact square in ℚ(i) — for instance a cubic scaled by `1/2`, whose
  leading coefficient is `1/2`. Such a curve is still PH with a
  rational speed, and its arc length and its planar offset are
  rational all the same; `exact::has_rational_preimage` asks the
  reconstruction's question without running into the refusal.
- The exact verifier covers **cubic and quintic** control points.
  Any other degree is `Error::Unsupported` — not a verdict.
- Planar offsets are exact rational Bézier curves
  (`RationalBezier2`), but `RationalBezier2::point` panics where
  the weight function vanishes (a cusp, where σ = 0); check
  `weight_at` first.
- Branch selection defaults to the exact functional J = ∫|r″|².
  The classical bending energy ∫κ²ds is transcendental over ℚ and
  cannot be compared exactly; it is computed by (budget-capped)
  adaptive quadrature and reported in every branch's metadata.
  The reasoning is `DECISIONS.md` D2.
- Spatial control-point reconstruction goes through the Hermite
  route and is subject to the gauge caveat (`DECISIONS.md` D8):
  it roundtrips this crate's own Hermite output and answers
  `NotPh` — never a wrong curve — for foreign-gauge input. Full
  identification is the 0.3 release.
- No rational PH curves yet (v0.4, feature `rational` — the roadmap
  below).

## Roadmap

- **v0.2** (shipped) — planar offsets (rational Bézier) with
  `RationalBezier2` as the offset sibling type; the exact rational
  backend and the exact planar reconstruction from control points
  (`from_control_points_exact`, with the
  `has_rational_preimage` predicate); feedrate planning and
  real-time interpolation (feature `feedrate`). Still open from
  this list: coefficient Jacobians (analytic gradients of
  frame/curvature/torsion w.r.t. pre-image coefficients — the
  PHODCOS result) behind a `grad` feature; exact planar Hermite
  *construction* over ℚ; RPH identification groundwork.
- **v0.3** — identification: decide PH-ness of float data with
  certificates (Farouki–Giannelli–Sestini; characterisations after
  Hormann–Romani–Viscardi 2024, CAGD 108:102256), including the
  H₁-linear-system spatial reconstruction scoped in D8.
- **v0.4** — the rational-PH track (feature `rational`): rational
  pre-images and framing motions — closed C∞ loops with exact
  frames, which polynomial PH cannot express.
- **v1.0** — the full CNC feedrate planning surface (the PHI
  three-phase core), with per-drive-axis kinematic limits in the API
  from the first draft of that surface. The `feedrate` feature of
  v0.2 is the first cut of it.

**First external consumer:** the Gettysburg simulation's march
pacing — units move along routes at paced speeds, which is
arc-length inversion as a hot loop. `examples/march_route.rs` is
the pattern; it dogfoods v0.2's spline + inversion path.

## Development

- `docs/PREREG.md` (GitHub repository) — the pre-registered test
  battery: every claim above names the test that would falsify it,
  registered before the implementation existed.
- `DECISIONS.md` — the design decisions, including two places the
  build corrected the design (D2: bending-energy selection; D8:
  the spatial gauge caveat).
- The battery: `cargo test --all-features` — the whole battery
  runs in seconds.
  Build matrix includes `no_std` configurations and
  clippy/rustdoc with warnings denied.

## License

MIT. The mathematics is Farouki's and the literature's; the
mistakes are ours and are recorded in `DECISIONS.md`.
