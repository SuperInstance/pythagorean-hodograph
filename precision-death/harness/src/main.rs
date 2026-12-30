// identity-death: sweep the PH perfect-square identity ‖r′‖² = σ² across
// numeric formats and scales, using the crate's own exact verifier as oracle.
//
// Framing: the crate's exact decision (verify_ph_planar / poly_sqrt_real) lives
// over Q (arbitrary-precision integers), so it has no internal rounding floor.
// We therefore quantize the *inputs* (Bezier control points) to each numeric
// grid, lift the quantized dyadic values back to exact rationals, and ask the
// crate's exact verifier whether the identity still holds.  Additionally we
// exercise the crate's float decision path (from_control_points + tol) to map
// the tolerance/scale boundary.

use pythagorean_hodograph::exact::{poly_sqrt_real, verify_ph_planar, ExactBudget, PhVerdict};
use pythagorean_hodograph::{Cx, PlanarPhQuintic, Rational, Vec2};
use std::fs;
use std::io::Write;

fn rat(n: i128, d: i128) -> Rational {
    Rational::from_ratio_i128(n, d).unwrap()
}

fn rat_from_f64(x: f64) -> Rational {
    if x == 0.0 {
        return Rational::int(0);
    }
    let bits = x.to_bits();
    let sign: i128 = if (bits >> 63) & 1 == 1 { -1 } else { 1 };
    let exp = ((bits >> 52) & 0x7ff) as i64;
    let mant = (bits & ((1u64 << 52) - 1)) as i128;
    let (m, e) = if exp == 0 {
        (mant, -1074i64)
    } else {
        (mant | (1i128 << 52), exp - 1075)
    };
    if m == 0 {
        return Rational::int(0);
    }
    if e >= 0 {
        if e > 60 {
            // fall back: parse via f64 display is lossy; values here stay small.
            return Rational::from_ratio_i128(sign * m, 1).unwrap() * rat(1i128 << (e.min(60)), 1);
        }
        Rational::from_ratio_i128(sign * m * (1i128 << e), 1).unwrap()
    } else {
        let sh = -e;
        assert!(sh <= 120, "denominator shift too large: {}", sh);
        Rational::from_ratio_i128(sign * m, 1i128 << sh).unwrap()
    }
}

// ---------------- grids ----------------

struct Tables {
    e4m3: Vec<f64>,
    e2m3: Vec<f64>,
    e3m2: Vec<f64>,
    e2m1: Vec<f64>,
}

fn build_tables() -> Tables {
    let mut e4m3 = Vec::new();
    for b in 0u32..=0x7fu32 {
        if b == 0x7f {
            continue;
        }
        let e = (b >> 3) & 0xf;
        let m = b & 0b111;
        let v = if e == 0 {
            (m as f64) / 512.0
        } else {
            ((8 + m) as f64) * 2f64.powi((e as i32) - 7) / 8.0
        };
        e4m3.push(v);
    }
    e4m3.sort_by(|a, b| a.partial_cmp(b).unwrap());
    e4m3.dedup();

    let mut e2m3 = Vec::new();
    for c in 0u32..32u32 {
        let e = (c >> 3) & 0b11;
        let m = c & 0b111;
        let v = if e == 0 {
            (m as f64) / 8.0
        } else {
            (1.0 + (m as f64) / 8.0) * 2f64.powi((e as i32) - 1)
        };
        e2m3.push(v);
    }
    e2m3.sort_by(|a, b| a.partial_cmp(b).unwrap());
    e2m3.dedup();

    let mut e3m2 = Vec::new();
    for c in 0u32..32u32 {
        let e = (c >> 2) & 0b111;
        let m = c & 0b11;
        let v = if e == 0 {
            ((m as f64) / 4.0) * 2f64.powi(1 - 3)
        } else {
            (1.0 + (m as f64) / 4.0) * 2f64.powi((e as i32) - 3)
        };
        e3m2.push(v);
    }
    e3m2.sort_by(|a, b| a.partial_cmp(b).unwrap());
    e3m2.dedup();

    let mut e2m1 = Vec::new();
    for c in 0u32..8u32 {
        let e = (c >> 1) & 0b11;
        let m = c & 0b1;
        let v = if e == 0 {
            (m as f64) / 2.0
        } else {
            (1.0 + (m as f64) / 2.0) * 2f64.powi((e as i32) - 1)
        };
        e2m1.push(v);
    }
    e2m1.sort_by(|a, b| a.partial_cmp(b).unwrap());
    e2m1.dedup();

    Tables { e4m3, e2m3, e3m2, e2m1 }
}

fn nearest_table(x: f64, table: &[f64]) -> f64 {
    let a = x.abs();
    if a == 0.0 {
        return 0.0;
    }
    let mut best = table[0];
    let mut bestd = (a - table[0]).abs();
    for &v in table.iter() {
        let d = (a - v).abs();
        if d < bestd {
            bestd = d;
            best = v;
        }
    }
    if x < 0.0 {
        -best
    } else {
        best
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Grid {
    Exact,
    Fp64,
    Fp32,
    E4M3,
    E2M3,
    E3M2,
    Nvfp4,
}

impl Grid {
    fn name(self) -> &'static str {
        match self {
            Grid::Exact => "exact",
            Grid::Fp64 => "fp64",
            Grid::Fp32 => "fp32",
            Grid::E4M3 => "fp8_e4m3",
            Grid::E2M3 => "fp6_e2m3",
            Grid::E3M2 => "fp6_e3m2",
            Grid::Nvfp4 => "nvfp4_e2m1",
        }
    }
    fn all() -> Vec<Grid> {
        vec![
            Grid::Exact,
            Grid::Fp64,
            Grid::Fp32,
            Grid::E4M3,
            Grid::E2M3,
            Grid::E3M2,
            Grid::Nvfp4,
        ]
    }
}

fn quantize(grid: Grid, coords: &[Rational; 12], t: &Tables) -> [f64; 12] {
    let mut out = [0f64; 12];
    match grid {
        Grid::Exact => {
            for i in 0..12 {
                out[i] = coords[i].to_f64();
            }
        }
        Grid::Fp64 => {
            for i in 0..12 {
                out[i] = coords[i].to_f64();
            }
        }
        Grid::Fp32 => {
            for i in 0..12 {
                out[i] = (coords[i].to_f64() as f32) as f64;
            }
        }
        Grid::E4M3 => {
            for i in 0..12 {
                out[i] = nearest_table(coords[i].to_f64(), &t.e4m3);
            }
        }
        Grid::E2M3 => {
            for i in 0..12 {
                out[i] = nearest_table(coords[i].to_f64(), &t.e2m3);
            }
        }
        Grid::E3M2 => {
            for i in 0..12 {
                out[i] = nearest_table(coords[i].to_f64(), &t.e3m2);
            }
        }
        Grid::Nvfp4 => {
            let vals: Vec<f64> = coords.iter().map(|c| c.to_f64()).collect();
            let maxv = vals.iter().fold(0.0f64, |a, &b| a.max(b.abs()));
            if maxv == 0.0 {
                return out;
            }
            let target = maxv / 6.0;
            let gexp = if target > 448.0 {
                ((target / 448.0).log2().floor() as i32) + 1
            } else {
                0
            };
            let g = 2f64.powi(gexp);
            let s_block = nearest_table(target / g, &t.e4m3);
            let s = s_block * g;
            if s == 0.0 {
                return out;
            }
            for i in 0..12 {
                let q = nearest_table(vals[i] / s, &t.e2m1);
                out[i] = q * s;
            }
        }
    }
    out
}

// ---------------- exact power-basis residual (for witness) ----------------

fn binom(n: usize, k: usize) -> i128 {
    let mut r = 1i128;
    for i in 0..k {
        r = r * (n - i) as i128 / (i + 1) as i128;
    }
    r
}

// Convert degree-4 Bernstein coefficients (hodograph) to power basis.
fn bern4_to_power(b: &[Rational]) -> Vec<Rational> {
    let n = 4usize;
    let mut out = vec![Rational::int(0); n + 1];
    for i in 0..=n {
        for j in 0..=(n - i) {
            let k = i + j;
            let mut term = b[i].clone()
                * Rational::from_i128(binom(n, i) * binom(n - i, j));
            if j % 2 == 1 {
                term = -term;
            }
            out[k] = out[k].clone() + term;
        }
    }
    out
}

// Check whether ‖r′‖² is a perfect-square (real) polynomial, via the crate.
fn ph_residual(qctrl: &[[Rational; 2]; 6]) -> String {
    let mut hx = Vec::with_capacity(5);
    let mut hy = Vec::with_capacity(5);
    let five = Rational::int(5);
    for i in 0..5 {
        let dx = (qctrl[i + 1][0].clone() - qctrl[i][0].clone()) * five.clone();
        let dy = (qctrl[i + 1][1].clone() - qctrl[i][1].clone()) * five.clone();
        hx.push(dx);
        hy.push(dy);
    }
    let px = bern4_to_power(&hx);
    let py = bern4_to_power(&hy);
    let mut p = vec![Rational::int(0); 9];
    for i in 0..px.len() {
        for j in 0..py.len() {
            // p[k] = px*px + py*py
            let _ = j;
        }
    }
    for a in 0..px.len() {
        for b in 0..px.len() {
            let k = a + b;
            p[k] = p[k].clone() + px[a].clone() * px[b].clone() + py[a].clone() * py[b].clone();
        }
    }
    let rp = pythagorean_hodograph::exact::RatPoly::new(p);
    match poly_sqrt_real(&rp, ExactBudget::default()) {
        Ok(Some(_)) => "sqrt_ok".to_string(),
        Ok(None) => "sqrt_none".to_string(),
        Err(e) => format!("budget_or_err:{:?}", e),
    }
}

// ---------------- seeds ----------------

struct Seed {
    name: String,
    ctrl: [[Rational; 2]; 6],
}

fn make_ctrl(w: [Cx<Rational>; 3]) -> [[Rational; 2]; 6] {
    let c = PlanarPhQuintic::<Rational>::from_preimage(Vec2::new(rat(0, 1), rat(0, 1)), w)
        .unwrap();
    let pts = c.control_points();
    std::array::from_fn(|i| [pts[i].x.clone(), pts[i].y.clone()])
}

fn scale_ctrl(base: &[[Rational; 2]; 6], num: i128, den: i128) -> [[Rational; 2]; 6] {
    let f = rat(num, den);
    std::array::from_fn(|i| {
        [
            base[i][0].clone() * f.clone(),
            base[i][1].clone() * f.clone(),
        ]
    })
}

fn make_seeds() -> Vec<Seed> {
    // B1: symmetric (all nonzero coords equal -> rounding is shape-preserving).
    let b1 = make_ctrl([
        Cx::new(rat(1, 1), rat(0, 1)),
        Cx::new(rat(0, 1), rat(1, 1)),
        Cx::new(rat(-1, 1), rat(0, 1)),
    ]);
    // wA: non-uniform integer control points {0,1,2,3,4} after *5.
    let wa = make_ctrl([
        Cx::new(rat(1, 1), rat(1, 1)),
        Cx::new(rat(1, 1), rat(0, 1)),
        Cx::new(rat(-1, 1), rat(1, 1)),
    ]);
    // wC: second non-uniform family, integer control points after *15.
    let wc = make_ctrl([
        Cx::new(rat(1, 1), rat(1, 1)),
        Cx::new(rat(2, 1), rat(1, 1)),
        Cx::new(rat(-1, 1), rat(0, 1)),
    ]);
    // generic non-dyadic PH curves (denominators 3 and 5)
    let b2 = make_ctrl([
        Cx::new(rat(1, 1), rat(1, 1)),
        Cx::new(rat(1, 2), rat(-1, 4)),
        Cx::new(rat(0, 1), rat(2, 1)),
    ]);
    let b3 = make_ctrl([
        Cx::new(rat(2, 1), rat(1, 1)),
        Cx::new(rat(1, 1), rat(-1, 1)),
        Cx::new(rat(-1, 1), rat(2, 1)),
    ]);
    let mut seeds = Vec::new();
    let mut add = |name: &str, base: &[[Rational; 2]; 6], n: i128, d: i128| {
        seeds.push(Seed {
            name: name.to_string(),
            ctrl: scale_ctrl(base, n, d),
        });
    };
    // NVFP4-friendly uniformly-scaled seed: control values {0, 0.75}
    add("b1_e2m1", &b1, 15, 4);
    // symmetric integer seed (benign-rounding control)
    add("b1_x5", &b1, 5, 1);
    // non-uniform integer family (values {0,1,2,3,4})
    add("wa_x5", &wa, 5, 1);
    add("wa_x85", &wa, 5 * 17, 1);
    // fractional dyadic seed: values {0, 17/16, 17/8, 51/16, 17/4} <= 4.25
    add("wa_x85_16", &wa, 5 * 17, 16);
    add("wa_x1285", &wa, 5 * 257, 1);
    add("wa_x20485", &wa, 5 * 4097, 1);
    add("wa_x327685", &wa, 5 * 65537, 1);
    // large-significand family for FP64 boundaries
    add("wa_x2p49", &wa, 5 * ((1i128 << 49) + 1), 1);
    add("wa_x2p46", &wa, 5 * ((1i128 << 46) + 1), 1);
    add("wa_x2p40", &wa, 5 * ((1i128 << 40) + 1), 1);
    add("wa_x2p36", &wa, 5 * ((1i128 << 36) + 1), 1);
    add("wa_x2p33", &wa, 5 * ((1i128 << 33) + 1), 1);
    // second non-uniform family
    add("wc_x15", &wc, 15, 1);
    add("wc_x15_17", &wc, 15 * 17, 1);
    // generic non-dyadic seeds
    add("b2_generic", &b2, 1, 1);
    add("b3_generic", &b3, 1, 1);
    seeds
}

fn coord_index(i: usize) -> String {
    format!("P{}.{}", i / 2, if i % 2 == 0 { "x" } else { "y" })
}

// Minimum binary significand bits needed to represent a rational exactly.
// Returns (is_dyadic, odd_significand_bits). Non-dyadic rationals can never
// be represented exactly in a binary floating grid at any precision.
fn sig_info(x: &Rational) -> (bool, u32) {
    let n: i128 = x.numerator_string().parse().unwrap_or(i128::MAX);
    let d: i128 = x.denominator_string().parse().unwrap_or(i128::MAX);
    let mut a = n.abs();
    let mut b = d.abs();
    while a != 0 && a % 2 == 0 {
        a /= 2;
    }
    while b != 0 && b % 2 == 0 {
        b /= 2;
    }
    if b != 1 {
        return (false, 0);
    }
    let nb = if a == 0 { 0 } else { 128 - a.leading_zeros() };
    (true, nb)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let outdir = if args.len() >= 3 && args[1] == "--out" {
        args[2].clone()
    } else {
        "results".to_string()
    };
    fs::create_dir_all(&outdir).unwrap();
    let tables = build_tables();
    let seeds = make_seeds();
    let grids = Grid::all();

    // 1. Exact-baseline confirmation + phase sweep.
    let mut phase_csv = String::new();
    phase_csv.push_str("seed,grid,scale_exp,scale,max_coeff_bits,dyadic,need_sig_bits,verdict,class,changed_coords,max_abs_err,max_rel_err,first_diff_coord,exact_value,quantized_value,residual\n");

    // witnesses: first flip per (seed, grid), plus per-cell detail
    let mut first_flip: Vec<(String, String, u32, String)> = Vec::new();
    let mut clean_json = String::new();
    let mut latest_alive: std::collections::HashMap<(String, String), u32> =
        std::collections::HashMap::new();

    for seed in &seeds {
        for &grid in &grids {
            let mut flipped_at: Option<(u32, String)> = None;
            for k in 0u32..=6 {
                let s = 10i128.pow(k);
                let mut target: [Rational; 12] = std::array::from_fn(|i| {
                    let p = i / 2;
                    let c = i % 2;
                    seed.ctrl[p][c].clone() * Rational::from_i128(s)
                });
                let mut maxbits = 0u64;
                for c in target.iter() {
                    maxbits = maxbits.max(c.coefficient_bits());
                }
                let vals = quantize(grid, &target, &tables);
                let qctrl: [[Rational; 2]; 6] = if grid == Grid::Exact {
                    // true control: exact rational inputs, no rounding at all
                    std::array::from_fn(|i| {
                        [
                            target[2 * i].clone(),
                            target[2 * i + 1].clone(),
                        ]
                    })
                } else {
                    std::array::from_fn(|i| {
                        [
                            rat_from_f64(vals[2 * i]),
                            rat_from_f64(vals[2 * i + 1]),
                        ]
                    })
                };
                let verdict = verify_ph_planar(&[
                    Vec2::new(qctrl[0][0].clone(), qctrl[0][1].clone()),
                    Vec2::new(qctrl[1][0].clone(), qctrl[1][1].clone()),
                    Vec2::new(qctrl[2][0].clone(), qctrl[2][1].clone()),
                    Vec2::new(qctrl[3][0].clone(), qctrl[3][1].clone()),
                    Vec2::new(qctrl[4][0].clone(), qctrl[4][1].clone()),
                    Vec2::new(qctrl[5][0].clone(), qctrl[5][1].clone()),
                ]);
                let is_ph = matches!(&verdict, Ok(PhVerdict::Ph { .. }));
                let is_err = verdict.is_err();

                // quantization error measured on the exact rationals
                let mut changed = 0usize;
                let mut max_abs = 0.0f64;
                let mut max_rel = 0.0f64;
                let mut first_idx: Option<usize> = None;
                let mut all_dyadic = true;
                let mut need_sig = 0u32;
                for i in 0..12 {
                    let qc = &qctrl[i / 2][i % 2];
                    if grid != Grid::Exact && qc != &target[i] {
                        changed += 1;
                        if first_idx.is_none() {
                            first_idx = Some(i);
                        }
                    }
                    let ae = (qc.clone() - target[i].clone()).to_f64().abs();
                    max_abs = max_abs.max(ae);
                    let tgt = target[i].to_f64().abs();
                    if tgt != 0.0 {
                        max_rel = max_rel.max(ae / tgt);
                    }
                    let (dy, sb) = sig_info(&target[i]);
                    if !dy {
                        all_dyadic = false;
                    }
                    need_sig = need_sig.max(sb);
                }
                let need_sig_i: i32 = if all_dyadic { need_sig as i32 } else { -1 };
                let class = if grid == Grid::Exact {
                    if is_ph { "exact" } else { "exact_odd" }
                } else if !is_ph {
                    "flip"
                } else if changed > 0 {
                    "benign"
                } else {
                    "exact"
                };
                // overflow marker: target magnitude exceeded fixed-grid max
                let mut overflow = false;
                if grid == Grid::E4M3 {
                    overflow = target.iter().any(|c| c.to_f64().abs() > 448.0);
                } else if grid == Grid::E2M3 {
                    overflow = target.iter().any(|c| c.to_f64().abs() > 7.5);
                } else if grid == Grid::E3M2 {
                    overflow = target.iter().any(|c| c.to_f64().abs() > 28.0);
                }
                let class_str = if is_err {
                    "degenerate"
                } else if overflow && !is_ph {
                    "flip_overflow"
                } else {
                    class
                };
                let residual = if !is_ph && !is_err && grid != Grid::Exact {
                    ph_residual(&qctrl)
                } else if is_err {
                    "zero_hodograph".to_string()
                } else {
                    String::new()
                };
                let is_clean = grid != Grid::Exact
                    && all_dyadic
                    && class_str == "flip"
                    && !seed.name.starts_with("b1_")
                    && !seed.name.contains("generic");
                if is_clean {
                    let ex: Vec<String> = target.iter().map(|c| format!("\"{}\"", c)).collect();
                    let qv: Vec<String> = vals.iter().map(|v| format!("{:.17e}", v)).collect();
                    clean_json.push_str(&format!(
                        "{{\"seed\":\"{}\",\"grid\":\"{}\",\"scale_exp\":{},\"scale\":{},\"need_sig_bits\":{},\"max_coeff_bits\":{},\"expected\":\"Ph\",\"observed\":\"{}\",\"changed_coords\":{},\"max_rel_err\":{:.6e},\"first_diff_coord\":\"{}\",\"exact\":[{}],\"quantized\":[{}],\"residual\":\"{}\"}}\n",
                        seed.name, grid.name(), k, s, need_sig_i, maxbits,
                        if is_ph { "Ph" } else if is_err { "Err" } else { "NotPh" },
                        changed, max_rel, coord_index(first_idx.unwrap()),
                        ex.join(","), qv.join(","), residual
                    ));
                }
                let (fd_name, exact_s, quant_s) = if let Some(i) = first_idx {
                    (
                        coord_index(i),
                        target[i].to_string(),
                        format!("{:.17e}", vals[i]),
                    )
                } else {
                    (String::new(), String::new(), String::new())
                };
                phase_csv.push_str(&format!(
                    "{},{},{},{},{},{},{},{},{},{},{:.6e},{:.6e},{},{},{},{}\n",
                    seed.name,
                    grid.name(),
                    k,
                    s,
                    maxbits,
                    if all_dyadic { 1 } else { 0 },
                    need_sig_i,
                    if is_ph { "Ph" } else if is_err { "Err" } else { "NotPh" },
                    class_str,
                    changed,
                    max_abs,
                    max_rel,
                    fd_name,
                    exact_s,
                    quant_s,
                    residual
                ));
                if is_ph {
                    latest_alive.insert((seed.name.clone(), grid.name().to_string()), k);
                } else if flipped_at.is_none() && grid != Grid::Exact {
                    flipped_at = Some((k, residual.clone()));
                }
            }
            if let Some((k, _res)) = flipped_at {
                let alive = latest_alive
                    .get(&(seed.name.clone(), grid.name().to_string()))
                    .copied();
                first_flip.push((
                    seed.name.clone(),
                    grid.name().to_string(),
                    k,
                    match alive {
                        Some(a) => format!("last_surviving_scale_exp={}", a),
                        None => "never_survived".to_string(),
                    },
                ));
            }
        }
    }

    fs::write(format!("{}/phase.csv", outdir), phase_csv).unwrap();
    fs::write(format!("{}/clean_flips.jsonl", outdir), clean_json).unwrap();

    // witnesses.json: first flip per (seed,grid) with exact inputs recovered from CSV later
    let mut wjson = String::from("{\n  \"first_flips\": [\n");
    for (i, (seed, grid, k, note)) in first_flip.iter().enumerate() {
        wjson.push_str(&format!(
            "    {{\"seed\": \"{}\", \"grid\": \"{}\", \"first_flip_scale_exp\": {}, \"{}\": true}}{}\n",
            seed,
            grid,
            k,
            note,
            if i + 1 < first_flip.len() { "," } else { "" }
        ));
    }
    wjson.push_str("  ]\n}\n");
    fs::write(format!("{}/first_flips.json", outdir), wjson).unwrap();

    // 2. Float decision path: from_control_points + tol.
    let mut fcsv = String::new();
    fcsv.push_str("precision,seed,scale_exp,tol_min_ok,ok_at_1e-9,ok_at_1e-6,max_hodograph_residual\n");
    let fseeds: Vec<&Seed> = seeds
        .iter()
        .filter(|s| {
            matches!(
                s.name.as_str(),
                "b1_x5" | "b1_e2m1" | "b2_generic" | "b1_x327685" | "b1_x20485"
            )
        })
        .collect();
    for sd in fseeds {
        for k in 0u32..=6 {
            let s = 10i128.pow(k);
            let target: [Rational; 12] = std::array::from_fn(|i| {
                let p = i / 2;
                let c = i % 2;
                sd.ctrl[p][c].clone() * Rational::from_i128(s)
            });
            // f32 path
            let c32: [Vec2<f32>; 6] = std::array::from_fn(|i| {
                Vec2::new(
                    (target[2 * i].to_f64() as f32),
                    (target[2 * i + 1].to_f64() as f32),
                )
            });
            let ok32 = |tol: f32| -> bool {
                PlanarPhQuintic::<f32>::from_control_points(&c32, tol).is_ok()
            };
            let mut lo = -20.0f32;
            let mut hi = 8.0f32;
            // find first exponent where ok
            let mut first_ok: Option<f32> = None;
            let mut e = lo;
            while e <= hi {
                if ok32(10f32.powf(e)) {
                    first_ok = Some(10f32.powf(e));
                    break;
                }
                e += 0.25;
            }
            let tol_min32 = if let Some(f) = first_ok {
                // refine between previous and f by bisection in log space
                let mut a = 10f32.powf(e - 0.25);
                let mut b = f;
                for _ in 0..25 {
                    let mid = ((a.ln() + b.ln()) / 2.0).exp();
                    if ok32(mid) {
                        b = mid;
                    } else {
                        a = mid;
                    }
                }
                Some(b)
            } else {
                None
            };
            let ok9_32 = ok32(1e-9);
            let ok6_32 = ok32(1e-6);
            fcsv.push_str(&format!(
                "f32,{},{},{:e},{},{},{}\n",
                sd.name,
                k,
                tol_min32.unwrap_or(f32::NAN),
                ok9_32,
                ok6_32,
                f64::NAN
            ));

            // f64 path
            let c64: [Vec2<f64>; 6] = std::array::from_fn(|i| {
                Vec2::new(
                    target[2 * i].to_f64(),
                    target[2 * i + 1].to_f64(),
                )
            });
            let ok64 = |tol: f64| -> bool {
                PlanarPhQuintic::<f64>::from_control_points(&c64, tol).is_ok()
            };
            let mut first_ok64: Option<f64> = None;
            let mut e64 = -20.0f64;
            while e64 <= 8.0 {
                if ok64(10f64.powf(e64)) {
                    first_ok64 = Some(10f64.powf(e64));
                    break;
                }
                e64 += 0.25;
            }
            let tol_min64 = if let Some(f) = first_ok64 {
                let mut a = 10f64.powf(e64 - 0.25);
                let mut b = f;
                for _ in 0..40 {
                    let mid = ((a.ln() + b.ln()) / 2.0).exp();
                    if ok64(mid) {
                        b = mid;
                    } else {
                        a = mid;
                    }
                }
                Some(b)
            } else {
                None
            };
            fcsv.push_str(&format!(
                "f64,{},{},{:e},{},{},{}\n",
                sd.name,
                k,
                tol_min64.unwrap_or(f64::NAN),
                ok64(1e-9),
                ok64(1e-6),
                f64::NAN
            ));
        }
    }
    fs::write(format!("{}/float_decision.csv", outdir), fcsv).unwrap();

    // 3. False-accept boundary: perturb a genuinely-PH curve so it is NotPh.
    let mut faccept = String::new();
    faccept.push_str("precision,delta,seed,scale_exp,tol_for_false_accept\n");
    for (prec, mode) in [("f32", 0), ("f64", 1)] {
        for &delta in &[1e-6f64, 1e-5, 1e-4, 1e-3, 1e-2] {
            for sd in seeds.iter().filter(|s| s.name == "b1_x5") {
                for k in 0u32..=2 {
                    let s = 10i128.pow(k);
                    let target: [Rational; 12] = std::array::from_fn(|i| {
                        let p = i / 2;
                        let c = i % 2;
                        sd.ctrl[p][c].clone() * Rational::from_i128(s)
                    });
                    // perturb P2.x by relative delta of curve scale
                    let mut tf: Vec<f64> = target.iter().map(|c| c.to_f64()).collect();
                    let mag = tf.iter().fold(0.0f64, |a, &b| a.max(b.abs()));
                    tf[4] += delta * mag;
                    if mode == 0 {
                        let c32: [Vec2<f32>; 6] = std::array::from_fn(|i| {
                            Vec2::new(tf[2 * i] as f32, tf[2 * i + 1] as f32)
                        });
                        let mut found = f64::NAN;
                        let mut e = -8.0f64;
                        while e <= 8.0 {
                            let t = 10f64.powf(e) as f32;
                            if PlanarPhQuintic::<f32>::from_control_points(&c32, t).is_ok() {
                                found = 10f64.powf(e);
                                break;
                            }
                            e += 0.25;
                        }
                        faccept.push_str(&format!("{},{:e},{},{},{:e}\n", prec, delta, sd.name, k, found));
                    } else {
                        let c64: [Vec2<f64>; 6] = std::array::from_fn(|i| {
                            Vec2::new(tf[2 * i], tf[2 * i + 1])
                        });
                        let mut found = f64::NAN;
                        let mut e = -8.0f64;
                        while e <= 8.0 {
                            let t = 10f64.powf(e);
                            if PlanarPhQuintic::<f64>::from_control_points(&c64, t).is_ok() {
                                found = 10f64.powf(e);
                                break;
                            }
                            e += 0.25;
                        }
                        faccept.push_str(&format!("{},{:e},{},{},{:e}\n", prec, delta, sd.name, k, found));
                    }
                }
            }
        }
    }
    fs::write(format!("{}/false_accept.csv", outdir), faccept).unwrap();

    println!("wrote results to {}", outdir);
}
