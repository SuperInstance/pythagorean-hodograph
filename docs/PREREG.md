# Pre-registered test battery — v0.1

Written **before** the implementation, per fleet discipline: every
claim the crate makes ships with the test that would falsify it.
Expected values come from sources independent of the code under test:
hand computation (reproduced with `sympy` at build time and pasted as
literals), the published incumbent crate's outputs (compat fixtures),
or mathematical identities that must hold for *any* correct
implementation (roundtrips, reproductions, polynomial identities).

Conventions: f64 tolerances are absolute unless stated. "Exact" means
`Rational` equality. A test that cannot fail is not in this battery.

## B1 — Planar quintic from a known pre-image (exact)

Pre-image over ℚ(i): w₀ = 1, w₁ = i, w₂ = −1 (Bernstein, degree 2),
P₀ = (0, 0).

- Hodograph Bernstein coefficients, control points, σ coefficients,
  and total arc length equal the values computed independently with
  `sympy` from r′ = w² (literals in the test).
- σ² ≡ ‖r′‖² as polynomials over ℚ (coefficient-wise equality).
- point(0) = P₀, point(1) = P₀ + ∫₀¹r′, deriv(0) = w₀², deriv(1) = w₂².

## B2 — Incumbent compat fixtures

Data: P₀=(0,0,0), P₁=(1, 0.3, 0.2), d₀=(0.2, 1, 0), d₁=(0.2, −1, 0.3)
(spatial Hermite). The incumbent 0.5.4's `Spline::hermite` on this
data produces one curve; that curve's point/derivative/speed at
t ∈ {0, ¼, ½, ¾, 1} were recorded from the published crate itself
(scratch probe, not a dependency) and are pasted as fixtures.

- The compat layer's spline reproduces the endpoints and end
  derivatives exactly (they are the Hermite data).
- **Membership:** at least one branch of our `SolutionSet` matches the
  incumbent's recorded points/speeds to 2×10⁻⁵ (f32 recording
  tolerance). We do *not* assert our best-branch equals theirs —
  branch selection legitimately differs (DECISIONS D2); suppressing
  the other branches is the incumbent's defect, not a fixture.

## B3 — Exact identities over ℚ (planar + spatial)

For a table of fixed rational pre-images (including zero components,
sign changes, and a pre-image with a repeated root):

- σ² ≡ ‖r′‖² coefficient-wise over ℚ.
- Total arc length over ℚ equals the `sympy`-computed fraction.
- `verify_ph` on the derived control points returns `Ph` with a σ
  whose square is ‖r′‖² (re-checked in the test, not trusted).
- Bending functional J over ℚ equals its `sympy` value.

## B4 — Hermite reproduction (f64, planar + spatial)

For a table of Hermite data sets (generic, near-straight,
large/small scale, end tangents near the ±x axis — the chart
singularity neighbourhood):

- Exactly 4 branches (quintic, both families), all distinct as curves
  (pairwise point distance at t = ½ above a data-scaled threshold,
  except for symmetric data where branches may coincide — those cases
  are listed explicitly in the test).
- Every branch reproduces (P₀, d₀, P₁, d₁) to 1×10⁻⁹.
- Metadata arc length of every branch ≥ |P₁ − P₀| (a curve is at
  least as long as its chord), with equality iff the data is a
  straight line.

## B5 — Arc-length inversion

- Roundtrip: for t₀ ∈ {0, 0.1, …, 1}, s = arc_length(t₀),
  param_at_arclength(s) = t₀ to 1×10⁻⁹ (f64), on planar and spatial
  quintics including one with a cusp (σ has a real root in (0,1):
  planar w with w(½) = 0).
- Endpoints: param_at_arclength(0) = 0, (total) = 1.
- Exact certification: over ℚ, for the B1 curve and rational s
  values, `certify_arclength_bracket(curve, s, lo, hi)` is true for a
  bracket computed from the f64 inversion (±10⁻⁶) and false for a
  bracket shifted by 10⁻².

## B6 — verify_ph verdicts

- Positive: control points of B1/B3 curves → `Ph` (+ σ certificate
  re-checked).
- Negative: the same control points with one interior point perturbed
  by 1/1000 → `NotPh`.
- Negative: a generic rational Bézier quintic (control points from a
  non-PH construction, e.g. an ordinary Hermite quintic through the
  same endpoints) → `NotPh`.
- Planar pre-image reconstruction: `from_control_points` over ℚ on
  B1's control points returns a pre-image whose hodograph reproduces
  the input control polygon exactly; on the perturbed polygon it
  errors `NotPh`.

## B7 — Frames

- ERF at t ∈ {0, ¼, ½, ¾, 1}: the three frame vectors are orthonormal
  to 1×10⁻¹² (f64), the first equals the unit tangent to 1×10⁻¹²,
  and the frame is right-handed (det = +1 to 1×10⁻¹²).
- Unnormalised ERF (Field path): each vector's squared norm equals
  σ(t)² exactly over ℚ for the B3 spatial curve.
- Spline frame continuity: for a spatial Catmull-Rom spline, the ERF
  at the end of segment k equals the ERF at the start of segment
  k + 1 to 1×10⁻⁹ (sign alignment, DECISIONS D5) while segment
  geometry is unchanged (points equal the per-segment Hermite
  construction).

## B8 — Yun squarefree / polynomial square test (exact)

- (x²−1)², (x−1)⁴(x+2)², 4(x²+2x+1)³·(x−3)² with even/odd exponent
  mixes: square iff all squarefree parts of odd multiplicity are
  constant and the leading coefficient is a rational square.
- Non-squares: x²+1 (irreducible, multiplicity 1), 2(x−1)² (leading
  coefficient 2 not a rational square), −(x−1)² (negative leading
  coefficient), x³ (odd degree).
- σ recovery: for p = σ₀² with σ₀ a literal rational polynomial,
  the recovered σ equals ±σ₀ coefficient-wise.

## B9 — Planar cubic

- From pre-image w(ξ) = (1−t)·1 + t·(1+i) over ℚ(i), P₀ = (0,0):
  hodograph, control points, σ, total length equal `sympy` literals;
  the cubic is a cuspidal cubic — deriv vanishes at the real root of
  w in [0,1] if one exists for the chosen data (data chosen so the
  cusp parameter is the literal ½: w = (1−2t) + 0i gives σ and length
  in closed form; both fixtures included).
- Hermite: data manufactured from a cubic (endpoints + end
  derivatives read off the fixture) → `hermite_c1` returns branches
  with zero residual reproducing the fixture; generic Hermite data →
  empty set with the displacement residual reported, not a silent fit.

## B10 — Errors, not panics

- Zero end derivative in Hermite data → typed `Error::ZeroDerivative`.
- Negative or over-total s in inversion → typed error.
- `Rational` division by zero in a public construction path →
  typed error where the API returns `Result`; raw field ops document
  the panic (same contract as `i128` division).
- Degenerate pre-image A ≡ 0 → typed error at construction.

## B11 — Build matrix

- `cargo test` (default features), `cargo test --all-features`,
  `cargo build --no-default-features` (no_std core),
  `cargo build --no-default-features --features libm` compile.
- Doc tests run and pass (every public API carries a runnable
  example — the agentic-docs requirement makes this a battery item,
  not a hope).
- `cargo clippy --all-targets --all-features` clean; rustdoc builds
  with `-D warnings`.

## B12 — Adversarial Hermite (the incumbent's cliff)

- Spatial Hermite with d₀ + d₁ exactly along +x and d₀, d₁ near the
  ±x axis (the inverse-solve singularity neighbourhood): all branches
  still reproduce the data to 1×10⁻⁹ (two-chart gauge, DECISIONS D4).
- Planar Hermite with d₀ a perfect-square Gaussian rational and
  rational endpoints: float construction's branches, converted
  control points, verify over ℚ as `Ph` (float→exact roundtrip
  through certification, tolerance-stated).

## Fixtures provenance

All literal expected values in tests carry a comment naming their
source: `sympy` script (kept in `tests/fixtures/README.md` with the
exact commands), the incumbent probe (B2), or a closed form derived
in the test comment. No expected value was produced by running the
code under test.
