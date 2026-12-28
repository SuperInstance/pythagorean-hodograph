# DECISIONS — pythagorean-hodograph

A running log of the choices made while building this crate, with the
reason for each. Background choices are made by the build lane and
recorded here rather than gated on a human (standing fleet rule).
Design of record: `ph-crate-design-2026-12-28.md` (fleet workspace);
frontier amendments: `ph-frontier-study-2026-12-28.md` §3.

## D1. Open decisions from the design (§10), resolved

1. **`Rational` is a first-class curve scalar** behind the `exact`
   feature (the design's lean). `PlanarPh…<Rational>` and
   `SpatialPh…<Rational>` are constructible from pre-images and
   evaluable end-to-end; `Rational` implements `Field` + `Real` and
   deliberately *not* `Float`, so an operation that needs √ of a
   non-square fails to compile in an exact path instead of silently
   degrading. Guardrails from the mcode consult apply: exact arithmetic
   is a verifier and constructor, never an inner loop; arc-length
   inversion stays floating-point, with the exact backend certifying
   brackets.
2. **Feedrate** (affects v1.0, not v0.1): the PHI three-phase profile
   core stays in 1.0; full CNC breadth (lookahead, tool compensation)
   is post-1.0. Per frontier amendment A3, when the `cnc` surface is
   drafted it takes **per-drive-axis limits from the start**
   (`axis_vel`/`axis_acc` arrays, binding axis reported per segment) —
   a scalar-only feed cap would ship already behind the 2025
   literature.
3. **Exact backend lives in-crate**, behind the `exact` feature,
   `no_std`-compatible (bigint from `num-bigint` with
   `default-features = false`). Zero *required* dependencies is the
   commitment; optional dependencies behind features are permitted by
   the design ("own minimal implementation or `num-bigint`"). We take
   `num-bigint` over a hand-rolled bigint: correctness of arbitrary
   precision arithmetic is exactly the kind of thing not to hand-roll
   under time pressure, and the feature is off by default.
4. **Glam interop + `compat` module ship in v0.1** (mcode: "the single
   highest-leverage adoption lever"). Feature `compat`, pulling
   `glam 0.24` — the incumbent's own glam version, so an incumbent
   user's existing glam types convert without a version bump on their
   side.
5. **Edition 2021, `rust-version = "1.81"`** — a deliberate deviation
   from the design's "edition 2024 / MSRV 1.81" pairing: edition 2024
   requires rustc ≥ 1.85, so the pairing was internally inconsistent.
   Nothing in v0.1 needs a 2024-only feature; `core::error::Error`
   (stable since 1.81) covers the no_std error impl. Edition 2021 also
   matches the incumbent's user base.

## D2. Bending-energy selection — design element corrected

The design (§5–§7) asks for branch selection by *exact* bending-energy
comparison, including over ℚ. **As literally stated this is not
attainable, and we do not pretend otherwise.** The bending energy
E = ∫₀¹ κ²σ dξ = ∫₀¹ |r′×r″|²/σ⁵ dξ is the integral of a *rational*
function. For a generic PH quintic, σ (degree 4) has non-rational
complex roots, so E is a ℚ-linear combination of logarithms and
arctangents of algebraic numbers — not a rational number, and exact
comparison of two branches' E over ℚ is a decision problem in a
transcendental extension, not a polynomial identity. (The incumbent's
25-point Riemann sum is still inexcusable — but the cure is not a
fictional exactness.)

What ships instead, and why it honours the design's intent:

- **All branches are returned** (the design's main point — no hidden
  suppression), each carrying metadata: exact total arc length,
  the exact polynomial bending functional
  **J = ∫₀¹ |r″(ξ)|² dξ** (a polynomial integral — exactly rational
  over ℚ, deterministic over floats; a classical fairness functional
  in the PH literature), and, on Float paths, the true bending energy
  E computed by adaptive Gauss–Legendre quadrature with an error
  estimate.
- **Default selection is by exact J** (`SelectionPolicy::MinBendingJ`);
  `SelectionPolicy::MinBendingEnergy` selects by the quadrature E on
  Float paths. Both policies are named for what they compute.

## D3. Seed-part inspection (process rule: inspect-first)

`pythagorean-exact` and `rational-rotations` were cloned and read in
full before any code was written here.

- Both are fixed-width (i128) and std-only; neither can serve as a
  dependency for a generic-scalar no_std crate. They are pattern
  sources, exactly as their `inspect-first` catalog stamps warned.
- Adopted patterns: checked arithmetic that *fails* (returns
  `None`/typed error) instead of wrapping or drifting
  (`rational-rotations`); cross-cancel-before-multiply to slow bit
  growth (`rational-rotations::Rational::mul` — our `Rational` does
  the same over `BigInt`); independently recomputed certificates
  (their `orthogonality_defect` — our `verify_ph` returns the σ it
  found so a caller can re-check σ² = ‖r′‖² without trusting us);
  documented bounded-exactness (their bit-growth accounting — our
  exact paths carry the same warning in the README).
- Not adopted: their i128 `Rational` itself (we need arbitrary
  precision behind the feature, and genericity over f32/f64).

## D4. Spatial Hermite gauge

The spatial C¹ Hermite construction needs a gauge for the end
pre-images A₀, A₂ (each is a one-parameter family). We fix the gauge
the way the published construction does: rotate the data by the unit
quaternion built from d₀+d₁, take the canonical (scalar-part-free,
w = 0) chart solution for each end in the rotated frame — with a
second chart (z = 0) as fallback near the first chart's singularity,
so the ν → 1 cliff the incumbent carries as a TODO is handled by
construction — solve the middle coefficient from the displacement
identity, and enumerate the four sign branches of (A₀, A₂). The
middle-coefficient formula was derived independently during the
build (the cross-term vanishes iff the blend coefficient is −3/4,
giving c = 120ΔP − 15(d₀+d₁) + 5(A₀iA₂\* + A₂iA₀\*),
A₁ = −¾(A₀+A₂) + r/4 with r·i·r\* = c) and agrees with the published
construction's constants. Every returned branch is verified against
the Hermite data it was asked to match (battery B4) — the contract is
data reproduction, not gauge identity with any other implementation.

## D5. Frame continuity in splines

A segment's geometry is unchanged by negating its whole pre-image
(A and −A give the same hodograph). We make spline frames continuous
by *sign alignment only*: flip a segment's pre-image iff
⟨A₂(prev), A₀(next)⟩ < 0. This provably preserves every segment's
curve. (The incumbent's fix-up multiplies pre-images by a non-unit
quaternion product, which does change segment geometry in general;
we do not replicate it, and the compat docs say so.)

## D6. Frontier amendments — what tier 1 preserves, what is recorded

From `ph-frontier-study-2026-12-28.md` §3 (Casey amendment, 08:33):

- **A1 — rational-PH track is v0.4 (feature `rational`), recorded in
  the roadmap.** Tier 1 is *not* redesigned around it. What tier 1
  preserves for it, concretely: (i) the pre-image is the public API
  and is stored as a first-class polynomial value, so a rational
  pre-image type can arrive as a sibling without touching the
  polynomial types; (ii) `speed_poly()` is a named, load-bearing
  accessor on every curve — a future rational σ has an obvious home
  beside it rather than requiring trait surgery; (iii) a
  `RationalBezier` type already enters in v0.2 (planar offsets return
  it), and the v0.4 track will give it a PH predicate + pre-image;
  (iv) no core trait is generalised to rational *functions* in 0.1 —
  the track arrives beside the core, per the study.
- **A2 — v0.2 note:** coefficient Jacobians (analytic gradients of
  point/frame/curvature/torsion w.r.t. pre-image coefficients, the
  PHODCOS result) join the v0.2 surface under a `grad` feature.
  Recorded; no tier-1 API cost (the derivative rules are polynomial
  identities over the same stored coefficients).
- **A3 — cnc:** per-axis limits designed in before the API freezes
  (see D1.2).
- **A4 — 0.3 identification basis:** Hormann–Romani–Viscardi 2024
  (CAGD 108:102256) is the primary planar identification basis,
  ahead of the 2015 constraint system; the Yun squarefree oracle in
  v0.1 already certifies reconstructions, which is the half of 0.3
  that tier 1 was asked to make safe.
- **A5 — MPH:** non-goal reworded to **watch** (G² MPH closed-form
  interpolation, MATCOM 250, 2026). Trigger recorded: pocketing /
  medial-axis demand would reopen it as an experimental module.
- **A6 — first external consumer:** the Gettysburg sim's march
  pacing, wired through v0.1's arc-length inversion once published;
  named as the dogfood target in the README roadmap, and embodied in
  `examples/march_route.rs`.
- A4 of the study (ATPH before single-segment spatial G²) and A6
  (no GPU/batch now; keep evaluation allocation-free, `eval_batch`
  a named post-1.0 candidate) are roadmap notes, recorded here.

## D7. Cubic Hermite is a compatibility question, not a solver

A planar PH cubic has 4 real degrees of freedom in its pre-image;
C¹ Hermite data over-determine it. `PlanarPhCubic::hermite_c1`
therefore solves the end pre-images from the end derivatives and
*checks* the implied displacement: branches whose displacement
residual is zero (exactly, over ℚ; within a caller-supplied tolerance
over floats) are returned, otherwise the set is empty and the
residual is reported. This is the honest form of the construction —
a cubic Hermite interpolant exists only for compatible data, and the
crate says so instead of silently fitting something else.

## D8. Spatial `from_control_points` goes through Hermite

Recovering a spatial pre-image from arbitrary Bézier control points
is the 0.3 identification problem, not a conversion. In v0.1,
`SpatialPhQuintic::from_control_points` (Float only) reconstructs
via the Hermite route — end derivatives from the control polygon's
end legs, displacement from the endpoints — and returns the branch
whose control points match the input within tolerance; if none
matches, the input was not (within tolerance) a PH quintic of this
form and the error says so. Planar control points, by contrast,
convert closed-form in both directions (the pre-image is recoverable
from the hodograph by one Gaussian-rational square root), over
floats and — when the square root exists in ℚ(i) — over ℚ.

**Amendment (build, 2026-12-28).** The battery caught the sharp
edge of this decision: the spatial Hermite problem's solution set
is a continuous family (each end pre-image carries a
stabiliser-circle gauge; the classical four branches are the
branches *of a gauge convention* — the incumbent's is its
`inverse_solve_quat` first-basis-element gauge, singular at ν → 1;
ours is the two-chart pivot of D4). Measured: for a curve built
from an arbitrary pre-image, our solver's nearest branch reproduces
the end data exactly but misses the control points by 1.8e-3 — a
different member of the family, not an error. Consequences, all
shipped: (1) `from_control_points` documents the gauge caveat and
never returns a non-matching curve (the `NotPh` is the honest
answer for foreign-gauge input); (2) Hermite-produced curves
roundtrip exactly (doc example + battery); (3) true
arbitrary-gauge identification — the H₁ linear system
`A₀iA₁* + A₁iA₀* = 2H₁` (solution affine over the kernel
span{A₀i}), with the H₂/H₃ consistency conditions pinning the
remaining parameters — is scoped explicitly into the 0.3
identification work, where the design already puts
Farouki–Giannelli–Sestini.

## D9 — Cold-agent test run before publish; its gaps fixed as documentation bugs

A zero-shot agent given only this repo completed the spline task
first-try (total 1052.0080 m; 60% point (615.8041, 36.4791)) and
filed seven gaps — full report in `docs/COLD-AGENT-TEST.md`. Six
were fixed before publish: runnable doc examples on all `PhSpline`
factories and primary queries (the "every public item" claim was
false there; READING-ORDER wording corrected), spline
signatures/trait-import asymmetry stated in AGENTS.md and rustdoc,
Catmull-Rom input constraints + error guidance documented, planar
fractional-station recipe added (Recipe 1b). Gap 7 (output
precision) noted as cosmetic, not fixed.
