#!/usr/bin/env python3
"""Deterministic reformatting of simulation CSV into the figure and table CSV.

This script NEVER simulates or manufactures data: it only reshapes completed
campaign output and skips a section whose source CSV is missing. Incomplete
campaigns (only a `*.partial` file) are never exported.

Output: results/paper/figure_data/Figures/<figure>_data/*.csv for production
(`full`) runs. With PAPER_RE_LIMIT=n or PAPER_PROBE=1 the matching `re_limit_n`
or `probe` campaigns are exported to results/paper/figure_data_<label>/ instead.
"""
from __future__ import annotations
import csv
import math
import os
import shutil
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if os.environ.get("PAPER_PROBE") == "1":
    MODE = "probe"
elif int(os.environ.get("PAPER_RE_LIMIT", "0")) > 0:
    MODE = "re_limit_" + os.environ["PAPER_RE_LIMIT"]
else:
    MODE = "full"
RAW = ROOT / "results" / "raw"
REV = ROOT / "results" / "paper"
OUT = REV / ("figure_data" if MODE == "full" else f"figure_data_{MODE}") / "Figures"
OUT.mkdir(parents=True, exist_ok=True)
T_START = 6.0


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def fmt(v):
    if isinstance(v, float):
        return "nan" if not math.isfinite(v) else f"{v:.10g}"
    return v


def write_csv(path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: fmt(row.get(k, "")) for k in fieldnames})
    print("CREATED", path.relative_to(ROOT))


def copy(path, newpath):
    newpath.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(path, newpath)
    print("COPIED", newpath.relative_to(ROOT))


def source(*parts):
    """Completed campaign CSV of the current run label, or None."""
    path = REV.joinpath(*parts[:-1], MODE, parts[-1])
    if path.exists():
        return path
    state = "incomplete (partial file present)" if Path(str(path) + ".partial").exists() else "missing"
    print(f"SKIP {path.relative_to(ROOT)}: {state}")
    return None


def F0(x):
    """Loading law F0(x) = [1 - (1 - e^-x)/x]^-1, stable for small x."""
    denom = (x / 2 - x * x / 6 + x ** 3 / 24 - x ** 4 / 120) if abs(x) < 1e-4 else 1 + math.expm1(-x) / x
    return 1 / denom


def key(x):
    return round(float(x), 9)


# ------------------------------------------------------------------ Figure 1
def fig1():
    base = RAW / "result_1_nutrient_transfer"
    if not (base / "mechanism_summary.csv").exists():
        print("SKIP Fig1: result_1 scripts have not been run")
        return
    dest = OUT / "fig_1_data"
    for k in ("low", "mid", "high"):
        rows = []
        for r in read_csv(base / f"mechanism_{k}_timeseries.csv"):
            if float(r["t_post"]) < -1e-8:
                continue
            # The final step of run_case can be a rounding-size micro-step; keep one row per time.
            if rows and abs(float(r["t_post"]) - rows[-1]["t_post"]) < 1e-6:
                rows.pop()
            rows.append({"t_post": float(r["t_post"]), "tau": r["tau_post"], "B": r["Phi_ratio_post"]})
        write_csv(dest / f"fig1_time_{k}.csv", ["tau", "B"], rows)
        p = read_csv(base / f"mechanism_{k}_snapshot_profiles.csv")
        write_csv(dest / f"fig1_profile_{k}.csv", ["x", "C", "Anorm", "e", "phinorm"],
                  [{"x": float(r["z"]) / .8, "C": r["C"], "Anorm": float(r["A"]) / .11,
                    "e": r["e"], "phinorm": float(r["phi"]) / .6} for r in p])
    copy(base / "fig1_C_asymptotic_profiles.csv", dest / "fig1_C_asymptotic_profiles.csv")
    s = read_csv(base / "mechanism_summary.csv")
    write_csv(dest / "fig1_cases.csv",
              ["case", "label", "BiC", "A0", "Hbio", "live_frac0", "t_start", "t_snapshot", "t_snapshot_sample", "Phi_ratio_post"],
              [{"case": r["case"], "label": r["label"], "BiC": r["BiC"], "A0": r["A0"],
                "Hbio": r["L0tilde"], "live_frac0": r["live_frac0"], "t_start": r["t_start"],
                "t_snapshot": r["t_snapshot"], "t_snapshot_sample": r["t_snapshot"],
                "Phi_ratio_post": r["Phi_ratio_post"]} for r in s])


# ------------------------------------------------- Figure 2 and admissibility
def fig2():
    base = RAW / "result_2_regime_map" / "test2_summary.csv"
    if not base.exists():
        print("SKIP Fig2: result_2 script has not been run")
        return
    dst = OUT / "fig_2_data"
    maps, grouped = [], defaultdict(dict)
    for r in read_csv(base):
        bi, a0, R = map(float, [r["Bi"], r["A0"], r["Phi_ratio_post"]])
        maps.append({"Bi": bi, "logBi": math.log10(bi), "A0": a0, "R": R, "logR": math.log10(R),
                     "regime": r["regime"], "phi_max": r["phi_max"]})
        grouped[bi][a0] = R
    write_csv(dst / "fig2_map.csv", ["Bi", "logBi", "A0", "R", "logR", "regime", "phi_max"], maps)
    cases = {0.01: "0p01", 0.02: "0p02", 0.041: "0p041", 0.08: "0p08", 0.16: "0p16"}
    for bi in sorted(grouped):
        missing = [k for k in cases if k not in grouped[bi]]
        if missing:
            raise ValueError(f"Fig2 Bi={bi} missing dose cuts {missing}; cannot create fig2_cuts.csv")
    cuts = [{"Bi": bi, "logBi": math.log10(bi), **{f"R_A0_{label}": grouped[bi][a] for a, label in cases.items()}}
            for bi in sorted(grouped)]
    write_csv(dst / "fig2_cuts.csv", ["Bi", "logBi"] + [f"R_A0_{x}" for x in cases.values()], cuts)


def admissibility():
    thr = source("main", "fig2_contour", "fig2_threshold.csv")
    if thr:
        rows = read_csv(thr)
        write_csv(OUT / "fig_2_data" / "fig2_threshold.csv", ["Bi", "logBi", "A0crit", "status"], rows)
        write_csv(OUT / "fig_sm_admissibility_data" / "benchmark_threshold.csv", ["Bi", "A0crit", "phi_max"],
                  [{"Bi": r["Bi"], "A0crit": r["A0crit"], "phi_max": r["phi_max_at_threshold"]}
                   for r in rows if r["status"] == "root"])
    src = source("main", "fig2_contour", "fig2_map_refined.csv")
    if src:
        m = sorted(read_csv(src), key=lambda r: (float(r["A0"]), float(r["Bi"])))
        rows = [{"Bi": float(r["Bi"]), "A0": float(r["A0"]),
                 "log10R": math.log10(max(float(r["R30"]), 1e-3)), "phi_max": float(r["phi_max"])} for r in m]
        dst = OUT / "fig_sm_admissibility_data"
        write_csv(dst / "benchmark_map.csv", ["Bi", "A0", "log10R", "phi_max"], rows)
        write_csv(dst / "benchmark_phi_gt1.csv", ["Bi", "A0", "phi_max"], [r for r in rows if r["phi_max"] > 1.0])


# ------------------------------------------- Figure 3: thresholds, loading law
def thresholds():
    dst = OUT / "fig_thresholds_data"
    # Analytic loading law (no fitted parameter) for the collapse panel.
    curve = [10 ** (-0.5 + 6.0 * k / 200) for k in range(201)]
    write_csv(dst / "F0_curve.csv", ["x", "F0m1"], [{"x": x, "F0m1": F0(x) - 1.0} for x in curve])

    src = source("main", "fig3_coupled", "thresholds.csv")
    if src:
        rows = read_csv(src)
        root = {(r["config"], key(r["Re"]), key(r["Da"]), r["A_bc"], key(r["eta"]), key(r["T"])): r
                for r in rows if r["status"] == "root"}
        # Main figure: equal transfer (eta = 1) and the Dirichlet limit, T = 30.
        for cfg, das in (("open", (60, 180, 600)), ("micro", (6, 18, 60))):
            res = sorted({key(r["Re"]) for r in rows if r["config"] == cfg})
            out = [{"Re": re, **{f"{bc}_{da}": float(root[(cfg, re, key(da), bc, 1.0, 30.0)]["A0crit"])
                                 if (cfg, re, key(da), bc, 1.0, 30.0) in root else float("nan")
                                 for da in das for bc in ("robin", "dirichlet")}} for re in res]
            write_csv(dst / f"thr_{cfg}.csv", ["Re"] + [f"{bc}_{da}" for da in das for bc in ("robin", "dirichlet")], out)
        # Every Robin threshold against the Dirichlet limit at the same (config, Re, Da, T).
        collapse = []
        for r in rows:
            if r["A_bc"] != "robin" or r["status"] != "root":
                continue
            k = (r["config"], key(r["Re"]), key(r["Da"]), "dirichlet", 1.0, key(r["T"]))
            if k not in root:
                continue
            eta, T, bi = float(r["eta"]), float(r["T"]), float(r["Bi_C"])
            x = eta * bi * (T - T_START) / 0.8
            rho = float(r["A0crit"]) / float(root[k]["A0crit"])
            collapse.append({"x": x, "rhom1": rho - 1, "Tw": T - T_START, "eta": eta, "config": r["config"],
                             "Re": float(r["Re"]), "Da": float(r["Da"]), "Bi_A": eta * bi,
                             "A0crit_robin": float(r["A0crit"]), "A0crit_dirichlet": float(root[k]["A0crit"]),
                             "F0m1": F0(x) - 1, "rel_dev": rho / F0(x) - 1})
        write_csv(dst / "collapse_campaign.csv",
                  ["x", "rhom1", "Tw", "eta", "config", "Re", "Da", "Bi_A", "A0crit_robin",
                   "A0crit_dirichlet", "F0m1", "rel_dev"], collapse)

    src = source("main", "fig3_coupled", "thresholds_stewart.csv")
    if src:
        rows = read_csv(src)
        by = defaultdict(dict)
        for r in rows:
            if r["status"] == "root":
                by[(float(r["Re"]), float(r["T_campaign"]))][r["A_bc"]] = r
        out = []
        for (re, T), v in sorted(by.items()):
            if "robin" not in v or "dirichlet" not in v:
                continue
            x = float(v["robin"]["x"])
            rho = float(v["robin"]["A0crit"]) / float(v["dirichlet"]["A0crit"])
            out.append({"x": x, "rhom1": rho - 1, "F0m1": F0(x) - 1, "Re": re, "T": T,
                        "Bi_C": float(v["robin"]["Bi_C"]), "A0crit_robin": float(v["robin"]["A0crit"]),
                        "A0crit_dirichlet": float(v["dirichlet"]["A0crit"]), "rel_dev": rho / F0(x) - 1})
        write_csv(dst / "collapse_reference.csv",
                  ["x", "rhom1", "F0m1", "Re", "T", "Bi_C", "A0crit_robin", "A0crit_dirichlet", "rel_dev"], out)

    src = source("main", "fig3_coupled", "thresholds_p.csv")
    if src:
        by = defaultdict(dict)
        for r in read_csv(src):
            by[(float(r["p"]), float(r["Re"]))][r["A_bc"]] = r
        out = []
        for (p, re), v in sorted(by.items()):
            rob, dir_ = v.get("robin"), v.get("dirichlet")
            ok = rob and dir_ and rob["status"] == "root" and dir_["status"] == "root"
            x = float(rob["x"]) if rob else float("nan")
            rho = float(rob["A0crit"]) / float(dir_["A0crit"]) if ok else float("nan")
            out.append({"p": p, "Re": re, "x": x,
                        "A0crit_robin": float(rob["A0crit"]) if rob else float("nan"),
                        "A0crit_dirichlet": float(dir_["A0crit"]) if dir_ else float("nan"),
                        "status_robin": rob["status"] if rob else "", "status_dirichlet": dir_["status"] if dir_ else "",
                        "rho": rho, "F0": F0(x), "rel_dev": rho / F0(x) - 1,
                        "phi_max_robin": rob["phi_max_at_threshold"] if rob else "",
                        "phi_max_dirichlet": dir_["phi_max_at_threshold"] if dir_ else ""})
        write_csv(dst / "thresholds_p.csv",
                  ["p", "Re", "x", "A0crit_robin", "A0crit_dirichlet", "status_robin", "status_dirichlet",
                   "rho", "F0", "rel_dev", "phi_max_robin", "phi_max_dirichlet"], out)


# --------------------------------------------- Figure 4: Stewart-informed controls
def control():
    src = source("main", "fig4_stewart", "fig4_stewart_paired.csv")
    if not src:
        return
    rows = []
    for r in read_csv(src):
        if abs(float(r["T_campaign"]) - 30.0) > 1e-9:
            continue
        rows.append({"Re": r["Re"], "tau": r["tau_w_Pa"], "U": r["U_m_s"],
                     "G_t": r["G_treated"], "G_u": r["G_untreated"],
                     "G_t0": r["G_treated_no_detach"], "G_u0": r["G_untreated_no_detach"],
                     "B_t": r["Btot_treated"], "B_u": r["Btot_untreated"],
                     "B_t0": r["Btot_treated_no_detach"], "B_u0": r["Btot_untreated_no_detach"],
                     "Erel": r["Erel"], "Erel_kd0": r["Erel_no_detach"], "dP": r["dP"], "mK": r["mK"],
                     "dD": r["dD"], "budget_sum": r["budget_sum"]})
    write_csv(OUT / "fig_control_data" / "control_T30.csv",
              ["Re", "tau", "G_t", "G_u", "G_t0", "G_u0", "B_t", "B_u", "B_t0", "B_u0",
               "Erel", "Erel_kd0", "dP", "mK", "dD", "budget_sum", "U"], rows)


def bikd():
    src = source("supplementary", "transfer_detachment_map", "transfer_detachment_map.csv")
    if not src:
        return
    rows = read_csv(src)
    for T in sorted({float(r["T_campaign"]) for r in rows}):
        sel = [r for r in rows if float(r["T_campaign"]) == T]
        bis = sorted({float(r["Bi_C"]) for r in sel})
        kfs = sorted({float(r["kd_fraction"]) for r in sel})
        out = [{"i": bis.index(float(r["Bi_C"])), "j": kfs.index(float(r["kd_fraction"])),
                "Bi_C": r["Bi_C"], "kd_frac": r["kd_fraction"], "Erel": r["Erel"],
                "G_t": r["G_treated"], "B_t": r["Btot_treated"]}
               for r in sorted(sel, key=lambda r: (float(r["kd_fraction"]), float(r["Bi_C"])))]
        write_csv(OUT / "fig_sm_bikd_data" / f"bikd_T{int(T)}.csv",
                  ["i", "j", "Bi_C", "kd_frac", "Erel", "G_t", "B_t"], out)


# ------------------------------------------------------- Supplementary sensitivities
def p_dose():
    src = source("supplementary", "p_dose_stewart", "sensitivity_p_dose.csv")
    if not src:
        return
    rows = read_csv(src)
    labels = {0.0: "p0", 0.5: "p05", 1.0: "p1", 2.0: "p2"}
    dst = OUT / "fig_pexp_data"
    for da in sorted({float(r["Da"]) for r in rows}):
        sel = [r for r in rows if float(r["Da"]) == da and r["normalisation"] == "weighted_Re1e4"
               and float(r["dose_factor"]) == 1.0]
        by = defaultdict(dict)
        for r in sel:
            by[float(r["Re"])][labels[float(r["p"])]] = r["Erel"]
            by[float(r["Re"])]["tau"] = r["tau_w_Pa"]
        write_csv(dst / f"erel_p_Da{int(da)}.csv", ["Re", "tau", "p0", "p05", "p1", "p2"],
                  [{"Re": re, **v} for re, v in sorted(by.items())])
    by = defaultdict(dict)
    for r in rows:
        if float(r["Da"]) == 180.0 and r["normalisation"] == "weighted_Re1e4":
            by[(float(r["Re"]), float(r["p"]))][f"dose{r['dose_factor'].replace('.', 'p')}"] = r["Erel"]
            by[(float(r["Re"]), float(r["p"]))]["tau"] = r["tau_w_Pa"]
    doses = sorted({k for v in by.values() for k in v if k.startswith("dose")})
    write_csv(dst / "erel_dose_Da180.csv", ["Re", "tau", "p"] + doses,
              [{"Re": re, "p": p, **v} for (re, p), v in sorted(by.items())])
    alt = defaultdict(dict)
    for r in rows:
        if float(r["Da"]) == 180.0 and float(r["dose_factor"]) == 1.0 and float(r["p"]) in (0.0, 2.0):
            alt[(float(r["Re"]), float(r["p"]))][r["normalisation"]] = r["Erel"]
            alt[(float(r["Re"]), float(r["p"]))]["tau"] = r["tau_w_Pa"]
    write_csv(dst / "erel_p_mref_alternative_Da180.csv", ["Re", "tau", "p", "weighted_Re1e4", "surface_Re1e5"],
              [{"Re": re, "p": p, **v} for (re, p), v in sorted(alt.items())])


def m_q():
    src = source("supplementary", "m_q_stewart", "sensitivity_m_q.csv")
    if not src:
        return
    by = defaultdict(dict)
    for r in read_csv(src):
        lab = f"m{int(float(r['m']))}" if r["family"] == "m" else f"q{r['q'].replace('.', 'p')}"
        by[float(r["Re"])].update({"tau": r["tau_w_Pa"], f"G_{lab}": r["G"], f"Btot_{lab}": r["B_tot"],
                                   f"Erel_{lab}": r["Erel"]})
    cols = sorted({k for v in by.values() for k in v if k != "tau"})
    write_csv(OUT / "fig_sm_mq_data" / "mq_Da180.csv", ["Re", "tau"] + cols,
              [{"Re": re, **v} for re, v in sorted(by.items())])


def thit():
    src = source("supplementary", "t_hit_exploratory", "t_hit.csv")
    if not src:
        return
    rows = read_csv(src)
    for cfg in ("open", "micro"):
        sel = [r for r in rows if r["config"] == cfg and r["variant"] == "B" and float(r["A0"]) == 0.08]
        res = sorted({float(r["Re"]) for r in sel}); das = sorted({float(r["Da"]) for r in sel})
        dd = {(float(r["Re"]), float(r["Da"])): r for r in sel}
        out = []
        for j, da in enumerate(das):
            for i, re in enumerate(res):
                r = dd[(re, da)]
                cen = r["censored_0p1"] == "true"
                out.append({"i": i, "j": j, "Re": re, "Da": da,
                            "log10_exposure": float("nan") if cen else math.log10(float(r["exposure_0p1"])),
                            "censored": int(cen), "R_Tmax": r["R_Tmax"],
                            "t_hit": r["t_hit_0p1"], "exposure": r["exposure_0p1"]})
        write_csv(OUT / "fig_sm_thit_data" / f"thit_{cfg}.csv",
                  ["i", "j", "Re", "Da", "log10_exposure", "censored", "R_Tmax", "t_hit", "exposure"], out)


def kappa_a():
    d = REV / "supplementary" / "antibiotic_depletion" / MODE
    src = source("supplementary", "antibiotic_depletion", "antibiotic_depletion_threshold_long.csv")
    if not src:
        return
    dst = OUT / "fig_app_daa_data"
    copy(d / "analytical_antibiotic_profiles.csv", dst / "app_daa_profiles_wide.csv")
    copy(d / "antibiotic_depletion_diagnostics.csv", dst / "app_daa_diagnostics.csv")
    r = read_csv(src)
    labels = {0.0: "0", 0.1: "0p1", 0.3: "0p3", 1.0: "1", 3.0: "3"}
    vals = defaultdict(dict)
    for row in r:
        vals[float(row["Bi"])][float(row["Da_a"])] = row
    grid = [{"Bi": bi, **{f"Acrit_Daa{label}": vals[bi][daa]["A0crit"] if vals[bi].get(daa, {}).get("status") == "root"
                          else "nan" for daa, label in labels.items()}} for bi in sorted(vals)]
    write_csv(dst / "app_daa_threshold_wide.csv", ["Bi"] + [f"Acrit_Daa{v}" for v in labels.values()], grid)
    copy(src, dst / "app_daa_threshold_long.csv")
    weak = d / "weak_depletion_mechanism.csv"
    if weak.exists():
        by = defaultdict(dict)
        for row in read_csv(weak):
            by[float(row["Bi_C"])][f"R_Daa{row['Da_a']}"] = row["R_post"]
        cols = sorted({k for v in by.values() for k in v}, key=lambda c: float(c[5:]))
        write_csv(dst / "weak_depletion.csv", ["Bi_C"] + cols, [{"Bi_C": b, **v} for b, v in sorted(by.items())])


def detachment_parameter_sensitivity():
    src = source("supplementary", "detachment_parameter_sensitivity", "detachment_parameter_sensitivity.csv")
    if not src:
        return
    rows = read_csv(src)
    dst = OUT / "fig_app_detachment_data"
    for fam, cfg, destprefix in (("clogging", "micro", "app_stress_micro_clogging"),
                                 ("kdmax", "micro", "app_stress_kdmax_micro"),
                                 ("kdmax", "open", "app_stress_kdmax_open")):
        selected = [r for r in rows if r["family"] == fam and r["config"] == cfg]
        by_re = defaultdict(lambda: defaultdict(list))
        for r in selected:
            by_re[float(r["Re"])][int(float(r["Da"]))].append(r)
        das = [6, 18, 60] if cfg == "micro" else [60, 180, 600]
        for field, suffix in (("G", "L"), ("B_tot", "Btot"), ("R_post", "Rpost")):
            output = []
            for re, byda in sorted(by_re.items()):
                entry = {"Re": re}
                for da in das:
                    points = [float(r[field]) for r in byda[da]]
                    entry[f"Da_{da}_min"] = min(points)
                    entry[f"Da_{da}_mean"] = sum(points) / len(points)
                    entry[f"Da_{da}_max"] = max(points)
                output.append(entry)
            cols = ["Re"] + [f"Da_{da}_{s}" for da in das for s in ("min", "mean", "max")]
            write_csv(dst / f"{destprefix}_{suffix}.csv", cols, output)


if __name__ == "__main__":
    print("Exporting run label:", MODE)
    fig1()
    fig2()
    admissibility()
    thresholds()
    control()
    bikd()
    p_dose()
    m_q()
    thit()
    kappa_a()
    detachment_parameter_sensitivity()
    print("Figure CSV exports are in", OUT.relative_to(ROOT))
