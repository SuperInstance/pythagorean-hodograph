# Cold-agent read-through test — 2026-12-28

The fleet's cold-agent standard: a zero-shot agent given **only this
repository** (docs, rustdoc, examples — no other context about the
crate) completes a real task. Gaps it hits are documentation bugs,
fixed before publish.

## Task given

> In the crate at `~/workspace/pythagorean-hodograph`, using ONLY
> the repository's own documentation (README.md, AGENTS.md,
> docs/READING-ORDER.md, the rustdoc comments, and the examples/),
> write a new example programme `examples/cold_agent_task.rs` that:
> builds a planar PH spline through the waypoints (0,0), (300,80),
> (650,40), (1000,200) (metres); computes the total arc length of
> the route; finds the point at 60% of the total arc length; prints
> both. Then compile and run it, and report (a) success/output and
> (b) a GAP LIST of every place the documentation was missing,
> wrong, ambiguous, or forced reading source code.

## Result: PASS — first attempt

Exit code 0, no warnings. Output:

```
total route length: 1052.0080 m
point at 60% of arc length (s = 631.2048 m): (615.8041, 36.4791)
```

Sanity: chord sum of the waypoints ≈ 1047.6 m; a 1052.0 m spline
length and a 60% point inside the second segment are plausible.
The programme is kept as `examples/cold_agent_task.rs`.

What worked as designed: the AGENTS.md decision tree chose the
factory; `examples/march_route.rs` supplied the copyable pattern;
the "global `u` is chord-weighted, not an arc-length fraction"
warning was clear and load-bearing (the agent did **not** use
`point(0.6)`).

## Gap list and dispositions

1. **"Every public item has a runnable example" was false for
   `PhSpline`** — its rustdoc was one descriptive sentence per
   method. *Fixed:* runnable doc examples added to
   `catmull_rom_planar`, `hermite_planar`, `catmull_rom_spatial`,
   `hermite_spatial`, `point`, `total_arc_length`,
   `param_at_arclength`; the READING-ORDER claim corrected to
   "every factory and primary query".
2. **No signature/type information for the planar spline in prose
   docs.** *Fixed:* signature + return type stated in the
   `catmull_rom_planar` rustdoc and in the AGENTS.md decision-tree
   section.
3. **Trait-import asymmetry unflagged** (`PhSpline` does not
   implement `PhCurve`; its methods are inherent). *Fixed:* stated
   in AGENTS.md and in the `total_arc_length` rustdoc.
4. **Input constraints for `catmull_rom_planar` undocumented**
   (minimum points, duplicates, error variants). *Fixed:*
   documented in the factory rustdoc and the AGENTS.md failure
   table (duplicates / exact backtracking → `ZeroDerivative`).
5. **No error-handling guidance for the factory** (why `unwrap()`
   is acceptable). *Fixed:* the rustdoc states exactly when the
   call can fail.
6. **No single recipe for this task shape.** *Fixed:* AGENTS.md
   Recipe 1b (planar spline + fractional station).
7. **Output precision unspecified.** *Noted, not fixed:* cosmetic;
   the examples' `{:.4}` style is the de-facto convention.

Transparency note from the agent: reading `src/spline.rs` exposed
function bodies, but the programme was derived from examples and
rustdoc; gaps 2–4 are precisely where the documentation layer (as
opposed to the example programmes) was thin.
