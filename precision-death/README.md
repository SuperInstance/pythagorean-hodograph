# identity-death — the death of a PH perfect-square identity

Experiment #6. Sweeps the pythagorean-hodograph identity `‖r′‖² = σ²` (the
polynomial `p = ‖r′‖²` must be the square of a real polynomial) across numeric
grids and scales using the crate's own exact verifier as oracle.

## Framing (important)

The crate's load-bearing decision (`exact::verify_ph_planar` → `poly_sqrt_real`
→ Yun squarefree test + `Rational::sqrt_exact` / `perfect_square`) is an
**exact-integer / ℚ** computation. It has no internal floating-point precision
floor; fed exact inputs it always answers exactly.

So the experiment measures the death of the identity under **input
quantization**: take an exact rational PH curve, quantize its Bézier control
points to each grid, lift the quantized dyadic values back to exact rationals,
and ask the crate's exact verifier whether `p` is still a perfect square.
Additionally it exercises the crate's **float** decision path
(`PlanarPhQuintic::from_control_points(ctrl, tol)`) to measure the tolerance/scale
flip boundary.

Grids: exact (control), fp64, fp32, fp8_e4m3 (254 finite codes), fp6_e2m3
(bias 1, max 7.5), fp6_e3m2 (bias 3, max 28), nvfp4 (block of 16, E2M1 elements
{0,±0.5,±1,±1.5,±2,±3,±4,±6} with an E4M3 block scale and power-of-two global
scale adjustment to stay in range, mirroring nvfp4-transport).

## Files

- `harness/src/main.rs` — deterministic Rust sweep (uses the crate + `exact`).
- `harness/src/bin/probe.rs` — probe of candidate preimages' control points.
- `analyze.py` — builds `results/summary.json` and prints the phase matrix.
- `run.sh` — rebuild + rerun the sweep and analysis.
- `results/phase.csv` — every cell: seed, grid, scale, sig bits, verdict, class,
  quantization error, witness coordinate, residual (crate `poly_sqrt_real` result).
- `results/clean_flips.jsonl` — full exact vs quantized 12-coordinate control
  polygons for every dyadic non-overflow flip.
- `results/float_decision.csv` — minimal tolerance where `from_control_points` succeeds.
- `results/false_accept.csv` — tolerance where a genuinely non-PH curve is accepted.
- `results/first_flips.json`, `results/summary.json` — rolled-up summaries.

## Run

    ./run.sh
