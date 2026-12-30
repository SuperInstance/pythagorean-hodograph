#!/usr/bin/env python3
"""Summarise identity-death results: phase boundaries, benign vs flip, witnesses."""
import csv, json, collections, sys, os

here = os.path.dirname(os.path.abspath(__file__))
res = os.path.join(here, "results")
rows = list(csv.DictReader(open(os.path.join(res, "phase.csv"))))
P = {"fp64": 53, "fp32": 24, "fp8_e4m3": 4, "fp6_e2m3": 4, "fp6_e3m2": 3, "nvfp4_e2m1": 2}
grids = ["exact", "fp64", "fp32", "fp8_e4m3", "fp6_e2m3", "fp6_e3m2", "nvfp4_e2m1"]
seeds = []
for r in rows:
    if r["seed"] not in seeds:
        seeds.append(r["seed"])

# 1. exact baseline sanity
exact_nonph = sum(1 for r in rows if r["grid"] == "exact" and r["verdict"] != "Ph")
assert exact_nonph == 0, f"exact baseline has {exact_nonph} non-Ph cells"

# 2. class counts
classes = {g: collections.Counter() for g in grids}
for r in rows:
    classes[r["grid"]][r["verdict"] + ":" + r["class"]] += 1

# 3. significand contingency: does need_sig_bits > precision predict loss of exactness?
cont = {}
for g in P:
    c1 = collections.Counter(); c2 = collections.Counter()
    for r in rows:
        if r["grid"] != g:
            continue
        sig = int(r["need_sig_bits"])
        v = r["verdict"]; cls = r["class"]
        key = "Ph" if v == "Ph" else ("Err" if v == "Err" else ("ovf" if cls == "flip_overflow" else "flip"))
        if sig >= 0 and sig <= P[g]:
            c1[key] += 1
        else:
            c2[key] += 1
    cont[g] = {"precision_bits": P[g], "within_precision": dict(c1), "exceeds_precision_or_nondyadic": dict(c2)}

# 4. phase matrix (first flip / die)
def cell(seed, g):
    rs = sorted([r for r in rows if r["seed"] == seed and r["grid"] == g], key=lambda r: int(r["scale_exp"]))
    flips = [r for r in rs if r["verdict"] != "Ph"]
    alive = [r for r in rs if r["verdict"] == "Ph"]
    if not flips:
        return "alive"
    if not alive:
        return "die@0(%s)" % flips[0]["class"]
    f = flips[0]
    return "flip@%s(sig%s)" % (f["scale_exp"], f["need_sig_bits"])

phase_matrix = {s: {g: cell(s, g) for g in grids} for s in seeds}

# 5. first clean (dyadic, non-uniform, non-overflow) flip witness per grid
clean = [json.loads(l) for l in open(os.path.join(res, "clean_flips.jsonl"))]
byc = collections.defaultdict(list)
for r in clean:
    byc[r["grid"]].append(r)
first_witness = {}
for g in P:
    rs = sorted(byc.get(g, []), key=lambda r: (r["scale_exp"], r["seed"]))
    first_witness[g] = rs[0] if rs else None

# 6. float-decision boundary
fdec = list(csv.DictReader(open(os.path.join(res, "float_decision.csv"))))
fdec_summary = {}
for prec in ("f32", "f64"):
    rs = [r for r in fdec if r["precision"] == prec and r["seed"] == "b1_x5"]
    fdec_summary[prec] = {
        "ok_at_1e-9_by_scale": {r["scale_exp"]: r["ok_at_1e-9"] == "True" for r in rs},
        "tol_min_ok_by_scale": {r["scale_exp"]: float(r["tol_min_ok"]) for r in rs},
    }

summary = {
    "cells": len(rows),
    "seeds": len(seeds),
    "grids": grids,
    "exact_baseline_non_ph": exact_nonph,
    "class_counts": {g: dict(classes[g]) for g in grids},
    "significand_contingency": cont,
    "first_clean_flip_witness": first_witness,
    "float_decision": fdec_summary,
    "phase_matrix": phase_matrix,
}
with open(os.path.join(res, "summary.json"), "w") as f:
    json.dump(summary, f, indent=2)

print("cells=%d seeds=%d exact_baseline_non_ph=%d" % (len(rows), len(seeds), exact_nonph))
for g in P:
    print("%-11s precision=%2d  within=%s  exceeds=%s" % (
        g, P[g], cont[g]["within_precision"], cont[g]["exceeds_precision_or_nondyadic"]))
print("\nfirst clean witness per grid:")
for g in P:
    w = first_witness[g]
    if w:
        print("  %-11s %s k=%s sig=%s first_diff=%s residual=%s" % (
            g, w["seed"], w["scale_exp"], w["need_sig_bits"], w["first_diff_coord"], w["residual"]))
print("\nphase matrix:")
for s in seeds:
    print("  %-13s %s" % (s, " ".join("%s=%s" % (g, phase_matrix[s][g]) for g in P)))
