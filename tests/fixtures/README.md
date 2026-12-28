# Fixture provenance

Every literal expected value in the test battery was produced
independently of the code under test.

## sympy fixtures (B1, B3, B9)

Generated 2026-12-28 with sympy 1.12 by expanding the defining
formulas (r′ = w² planar, r′ = A·i·A\* spatial) symbolically and
converting power-basis results to Bernstein form via
`B_j = Σ_{k≤j} C(j,k)/C(n,k) · a_k`. Regenerate with the scripts in
the build record; the values used:

**B1** — planar quintic, w Bernstein coeffs (1, i, −1), P₀ = (0,0):
- hodograph power coeffs: 1, −4+4i, −12i, 8+8i, −4
- control points: (0,0), (1/5,0), (1/5,1/5), (0,1/5), (0,0), (1/5,0)
- σ power coeffs: 1, −4, 8, −8, 4; σ Bernstein coeffs: 1, 0, 1/3, 0, 1
- total arc length: 7/15
- J = ∫₀¹|r″|² dξ = 384/35 (verified by two independent sympy
  expansions of |h′(t)|²)

**B9a** — planar cubic, w Bernstein coeffs (1, 1+i), P₀ = (0,0):
- hodograph power coeffs: 1, 2i, −1
- control points: (0,0), (1/3,0), (2/3,1/3), (2/3,1)
- σ power coeffs: 1, 0, 1; total length 4/3

**B9b** — planar cubic, w(ξ) = 1 − 2ξ (real), P₀ = (0,0):
- hodograph power coeffs: 1, −4, 4; control points (0,0), (1/3,0),
  (0,0), (1/3,0); total length 1/3; cusp at ξ = ½ (σ(½) = 0).

## Incumbent fixtures (B2)

Produced by a scratch binary depending on the published
`pythagorean-hodographs` 0.5.4 crate (not a dependency of this
crate), evaluating its `Spline::hermite` on the B2 data and printing
point/derivative/speed at t ∈ {0, ¼, ½, ¾, 1} in f32. The printed
values are pasted into `tests/battery_b2_compat.rs`.

B2 data: `P0 = (0,0,0)`, `P1 = (1, 0.3, 0.2)`, `d0 = (0.2, 1, 0)`,
`d1 = (0.2, −1, 0.3)`. Recorded 2026-12-28 from the published crate:

| t | point | derivative | speed |
|---|-------|------------|-------|
| 0 | (0, 0, 0) | (0.2, 1.0, 0) | 1.0198039 |
| 0.25 | (0.1559847, 0.2628178, 0.0075965) | (1.0157017, 1.0040039, 0.0616756) | 1.4295027 |
| 0.5 | (0.4738024, 0.4571468, 0.0372616) | (1.4304296, 0.4763272, 0.1922487) | 1.5198604 |
| 0.75 | (0.8145429, 0.4764723, 0.1077602) | (1.1728866, −0.3388770, 0.3631061) | 1.2737136 |
| 1 | (1.0, 0.3, 0.2) | (0.2, −1.0, 0.3) | 1.0630145 |

Incumbent's unnormalised pre-image quaternion at t = 0.5:
`(x, y, z, w) = (−0.0903479, 0.9208105, −0.1806958, −0.7944526)`
(recorded for the ERF cross-check; comparable up to branch and the
double cover).

**Incumbent defect, recorded:** its `arc_length(0)` returns
−0.2039608 (= −σ(0)/5), not 0 — its arc-length polynomial carries
a constant offset; its `arc_length(1)` reads 1.1218278. This
crate's `arc_length(0)` is 0 by construction; B2 therefore
compares point/derivative/speed only, as pre-registered.
