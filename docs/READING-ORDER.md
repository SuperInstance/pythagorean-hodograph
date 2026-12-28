# Reading order

Two ways in, depending on why you are here.

## You have a task

1. **`AGENTS.md`** — the decision tree (which curve type, which
   branch, exact vs float), the failure-mode table, and the
   recipes. Most tasks end here, plus one example.
2. **The matching example** in `examples/`:
   - toolpath / stations → `hermite_toolpath.rs`
   - choosing a branch → `planar_branches.rs`
   - distance-along-path questions → `arclength_inversion.rs`
   - proving a curve is PH → `certify_curve.rs`
   - pacing along a route → `march_route.rs`
3. **The rustdoc for the two or three items you are calling** —
   every factory and primary query carries a runnable, doc-tested example; `cargo doc --open`
   or docs.rs.
4. Only if something surprises you: `DECISIONS.md` D2 and D8
   (the two places behaviour is deliberately non-obvious).

## You are exploring

1. **README.md** — what a PH curve is and why arc length being a
   polynomial matters.
2. **Crate-level rustdoc** (`src/lib.rs`) — the same story with
   the module map.
3. **`src/planar.rs`** — the planar family is the cleanest form of
   every idea in the crate (pre-image, hodograph, σ, Hermite
   branches, reconstruction).
4. **`src/spatial.rs`** — the quaternion version, plus the ERF.
5. **`src/exact.rs`** — the certification story (Yun squarefree,
   Gaussian square roots, bracket certificates).
6. **`docs/PREREG.md` + `tests/`** — what is actually guaranteed,
   stated as falsifiable tests.
7. **`DECISIONS.md`** — the full design record, including the
   roadmap reasoning for v0.2–v1.0.
