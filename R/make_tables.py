"""Generate LaTeX table bodies from the parsed simulation tables and the
empirical summaries. Each table is written to outputs/tables/<name>.tex and
substituted into the manuscript by build_manuscript.py, so every number in
the paper is traceable to a CSV file.
Usage: python3 make_tables.py   (run from R/)
"""
import os
import numpy as np
import pandas as pd

ST = "../outputs/simulation_tables"
OUT = "../outputs/tables"
os.makedirs(OUT, exist_ok=True)
sm = pd.read_csv(f"{ST}/parsed_summary.csv")
sg = pd.read_csv(f"{ST}/parsed_significance.csv")

LAB = {"EEN-D2": "EEN-D2", "EEN-D1": "EEN-D1", "EN-D2": "EN-D2",
       "Smooth-LASSO": "Smooth-LASSO", "Adaptive LASSO": "Adaptive LASSO",
       "Sparse Fused LASSO": "Sparse Fused LASSO", "Fused LASSO": "Fused LASSO",
       "Trend Filtering": "Trend Filtering", "LASSO": "LASSO",
       "Elastic Net": "Elastic Net"}
ORDER = ["EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO", "Adaptive LASSO",
         "LASSO", "Elastic Net", "Sparse Fused LASSO", "Fused LASSO",
         "Trend Filtering"]
SCEN = ["smooth_two_bump", "smooth_linear_tent", "piecewise_constant",
        "sparse_nonsmooth", "mixed"]
SCEN_LAB = ["Two-bump", "Tent", "Piecewise", "Spikes", "Mixed"]
BW = ["smooth_two_bump", "smooth_two_bump_sigma2", "smooth_two_bump_sigma3",
      "smooth_two_bump_sigma5"]


def get(cfg, m, col):
    return sm[(sm.Config == cfg) & (sm.Method == m)][col].iloc[0]


def ratio(cfg, m, metric):
    r = sg[(sg.Config == cfg) & (sg.Metric == metric) &
           (sg.Comparison == f"{m} vs EEN-D2")]
    return r.iloc[0] if len(r) else None


def f3(x):
    return "---" if pd.isna(x) else f"{x:.3f}"


def write(name, body):
    open(f"{OUT}/{name}.tex", "w").write(body)


# ---- scenario characteristics ------------------------------------------------
rows = []
for c, l in zip(SCEN + BW[1:], SCEN_LAB + [r"Two-bump, $\sigma_b=2$",
                                            r"Two-bump, $\sigma_b=3$",
                                            r"Two-bump, $\sigma_b=5$"]):
    rows.append(f"{l} & {get(c, 'EEN-D2', 'n_active_mean'):.1f} & "
                f"{get(c, 'EEN-D2', 'snr_mean'):.1f} \\\\")
write("tab_scenario_chars", "\n".join(rows))

# ---- design target: all methods ----------------------------------------------
rows = []
c = "smooth_two_bump"
best = {k: (sm[(sm.Config == c)][k].min() if k in ("L2_mean", "PE_mean", "FDR_mean")
            else sm[(sm.Config == c)][k].max()) for k in
        ("L2_mean", "PE_mean", "TPR_mean", "FDR_mean", "MCC_mean")}
for m in sorted(ORDER, key=lambda m: get(c, m, "L2_mean")):
    def cell(k, sdk=None):
        v = get(c, m, k)
        if pd.isna(v):
            return "---"
        s = f"{v:.3f}" + (f" ({get(c, m, sdk):.3f})" if sdk else "")
        return f"\\textbf{{{s}}}" if np.isclose(v, best[k]) else s
    rows.append(f"{LAB[m]} & {cell('L2_mean','L2_sd')} & {cell('PE_mean','PE_sd')} & "
                f"{f3(get(c, m, 'PE_median'))} & {cell('TPR_mean')} & {cell('FDR_mean')} & "
                f"{cell('MCC_mean')} & {get(c, m, 'n_selected'):.1f} \\\\")
write("tab_main", "\n".join(rows))

# ---- mean L2 and PE by scenario ----------------------------------------------
for metric, col in (("L2", "L2_mean"), ("PE", "PE_mean")):
    rows = []
    best = {s: sm[sm.Config == s][col].min() for s in SCEN}
    for m in ORDER:
        cells = []
        for s in SCEN:
            v = get(s, m, col)
            t = f"{v:.3f}"
            cells.append(f"\\textbf{{{t}}}" if np.isclose(v, best[s]) else t)
        rows.append(f"{LAB[m]} & " + " & ".join(cells) + " \\\\")
    write(f"tab_scen_{metric}", "\n".join(rows))

# ---- geometric-mean ratios vs EEN-D2 with Holm significance ------------------
for metric in ("L2", "PE"):
    rows = []
    for m in ORDER[1:]:
        cells = []
        for s in SCEN:
            r = ratio(s, m, metric)
            t = f"{r.Estimate:.2f}"
            if r.P_t_holm >= 0.05:
                t += "$^{\\circ}$"
            cells.append(t)
        rows.append(f"{LAB[m]} & " + " & ".join(cells) + " \\\\")
    write(f"tab_ratio_{metric}", "\n".join(rows))

# ---- factorial decomposition --------------------------------------------------
fx = pd.read_csv(f"{ST}/table_factorial_log_effects.csv")
CFG_LAB = dict(zip(SCEN + BW[1:], SCEN_LAB + [r"Two-bump, $\sigma_b=2$",
                                              r"Two-bump, $\sigma_b=3$",
                                              r"Two-bump, $\sigma_b=5$"]))
rows = []
for c in SCEN + BW[1:]:
    a = fx[(fx.Config == c) & (fx.Metric == "L2")].iloc[0]
    b = fx[(fx.Config == c) & (fx.Metric == "PE")].iloc[0]
    rows.append(f"{CFG_LAB[c]} & {a.w_at_D2:+.3f} & {a.D2_at_adaptive:+.3f} & "
                f"{a.interaction:+.3f} & {b.w_at_D2:+.3f} & {b.D2_at_adaptive:+.3f} & "
                f"{b.interaction:+.3f} \\\\")
write("tab_factorial", "\n".join(rows))

# ---- bump width ----------------------------------------------------------------
BWM = ["EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO", "Adaptive LASSO", "LASSO",
       "Sparse Fused LASSO", "Trend Filtering"]
rows = []
for metric, col in (("L2", "L2_mean"), ("PE", "PE_mean")):
    rows.append(f"\\multicolumn{{5}}{{l}}{{\\textit{{{'L2 error' if metric=='L2' else 'Prediction error'}}}}} \\\\")
    best = {c: min(get(c, m, col) for m in BWM) for c in BW}
    for m in BWM:
        cells = []
        for c in BW:
            v = get(c, m, col)
            t = f"{v:.3f}"
            cells.append(f"\\textbf{{{t}}}" if np.isclose(v, best[c]) else t)
        rows.append(f"{LAB[m]} & " + " & ".join(cells) + " \\\\")
    if metric == "L2":
        rows.append("\\midrule")
write("tab_bump", "\n".join(rows))

# ---- diagnostics ------------------------------------------------------------------
rows = []
for c in SCEN + BW[1:]:
    rows.append(f"\\multicolumn{{6}}{{l}}{{\\textit{{{CFG_LAB[c]}}}}} \\\\")
    for m in ["EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO"]:
        rows.append(f"\\quad {m} & {get(c, m, 'final_nonconv'):.3f} & "
                    f"{get(c, m, 'nonconv_frac'):.3f} & {get(c, m, 'interp_frac'):.3f} & "
                    f"{get(c, m, 'l1_edge_mean'):.3f} & {get(c, m, 'l2_edge_mean'):.3f} \\\\")
write("tab_diag", "\n".join(rows))
print("simulation tables written:", sorted(os.listdir(OUT)))


# =========================== empirical tables =================================
EMP = "../outputs/empirical"
if os.path.exists(f"{EMP}/empirical_summary.csv"):
    es = pd.read_csv(f"{EMP}/empirical_summary.csv")
    et = pd.read_csv(f"{EMP}/empirical_tests.csv")
    DS = [d for d in ["tecator_fat", "tecator_water", "tecator_protein",
                      "gasoline_octane", "corn_moisture", "cookie_fat",
                      "cookie_sucrose", "weather_logprec"] if d in set(es.dataset)]
    DS_LAB = {"tecator_fat": "Tec.\\ fat", "tecator_water": "Tec.\\ water",
              "tecator_protein": "Tec.\\ protein", "gasoline_octane": "Gasoline",
              "corn_moisture": "Corn", "cookie_fat": "Dough fat",
              "cookie_sucrose": "Cookie sucr.", "weather_logprec": "Weather"}
    EMETH = ["EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO", "Adaptive LASSO",
             "LASSO", "Elastic Net", "Sparse Fused LASSO", "Trend Filtering", "PLS"]
    write("emp_header", " & ".join(["Method"] + [DS_LAB[d] for d in DS]) + " \\\\")
    write("emp_colspec", "l" + "c" * len(DS))
    rows = []
    for m in EMETH:
        cells = []
        for d in DS:
            r = es[(es.dataset == d) & (es.method == m)].iloc[0]
            best = es[es.dataset == d].rmse.min()
            if m == "EEN-D2":
                t = f"{r.rmse:.3g}"
            else:
                t = f"{r.rel_to_een:.3f}"
                tt = et[(et.dataset == d) & (et.method == m)].iloc[0]
                if tt.p_holm < 0.05:
                    t += "$^{*}$"
            if np.isclose(r.rmse, best):
                t = f"\\textbf{{{t}}}"
            cells.append(t)
        rows.append(f"{m} & " + " & ".join(cells) + " \\\\")
        if m == "EEN-D2":
            rows.append("\\midrule")
    write("emp_rmse", "\n".join(rows))
    # data set description + EEN-D2 tuning diagnostics
    rows = []
    for d in DS:
        dd = readd = None
        meta = {"tecator_fat": (215, 100, "850--1050 nm"), "tecator_water": (215, 100, "850--1050 nm"),
                "tecator_protein": (215, 100, "850--1050 nm"), "gasoline_octane": (60, 401, "900--1700 nm"),
                "corn_moisture": (80, 350, "1100--2496 nm"), "cookie_fat": (72, 350, "1100--2496 nm"),
                "cookie_sucrose": (72, 350, "1100--2496 nm"), "weather_logprec": (35, 365, "days 1--365")}[d]
        g = es[es.dataset == d].set_index("method")
        rows.append(f"{DS_LAB[d]} & {meta[0]} & {meta[1]} & {meta[2]} & "
                    f"{g.loc['EEN-D2','n_selected']:.0f} & {g.loc['EN-D2','n_selected']:.0f} & "
                    f"{g.loc['EEN-D2','lambda2_zero']:.1f} & {g.loc['EEN-D2','l1_floor']:.1f} & "
                    f"{g.loc['EN-D2','l1_floor']:.1f} & {g.loc['LASSO','l1_floor']:.1f} \\\\")
    write("emp_data", "\n".join(rows))
    print("empirical tables written for", DS)

# ======================= semi-synthetic table ===============================
SS = "../outputs/semisynthetic/semisynthetic_tests.csv"
if os.path.exists(SS):
    ss = pd.read_csv(SS)
    sm2 = pd.read_csv("../outputs/semisynthetic/semisynthetic_summary.csv")
    rows = []
    for m in ["EEN-D2", "EEN-D1", "EN-D2", "Smooth-LASSO", "Adaptive LASSO", "LASSO",
              "Elastic Net", "Trend Filtering", "PLS"]:
        cells = []
        for w in ["narrow", "wide"]:
            for metric in ["L2", "PE"]:
                s0 = sm2[(sm2.width == w) & (sm2.method == m)].iloc[0]
                if m == "EEN-D2":
                    t = f"{s0[metric + '_mean']:.3f}"
                else:
                    r = ss[(ss.width == w) & (ss.method == m) & (ss.metric == metric)].iloc[0]
                    t = f"{r.ratio:.2f}" + ("" if r.p_holm < 0.05 else "$^{\\circ}$")
                best = sm2[sm2.width == w][metric + "_mean"].min()
                if np.isclose(s0[metric + "_mean"], best):
                    t = f"\\textbf{{{t}}}"
                cells.append(t)
        rows.append(f"{m} & " + " & ".join(cells) + " \\\\")
        if m == "EEN-D2":
            rows.append("\\midrule")
    write("ss_table", "\n".join(rows))
    print("semi-synthetic table written")

COL = "../outputs/empirical/design_collinearity.csv"
if os.path.exists(COL):
    c = pd.read_csv(COL)
    nm = {"tecator": "Tecator", "gasoline": "Gasoline", "corn": "Corn", "cookie": "Dough", "weather": "Weather"}
    rows = []
    for _, r in c.iterrows():
        lab = nm.get(r.design, r.design.replace("AR(1) rho=0.7, draw", "AR(1), $\\rho=0.7$, draw"))
        rows.append(f"{lab} & {r.n} & {r.p} & {r.pc99} & {r.pc999} & {r.log10_sv1_sv20:.2f} \\\\")
    write("collin", "\n".join(rows))
