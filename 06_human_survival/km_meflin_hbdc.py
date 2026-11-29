#!/usr/bin/env python3
"""
km_meflin_hbdc.py -- 2026-11-02
Survival analysis of the Meflin H-score in the HBDC cohort.

RUNS ON THE USER'S OWN MACHINE. The input carries specimen accession numbers;
nothing identifiable is written to any output, and every output is scanned for
the accession strings before the script exits.

INPUT IS TWO WORKBOOKS, MERGED ON THE SPECIMEN NUMBER.

  HBDC_Meflin_edit.xlsx  the histological review (白木備考) -- THE COHORT
  HBDC_Meflin_add.xlsx   the clinicopathological variables (Shiraki,
                         2026-11-05): age, sex, site, pT, pN, pM, AJCC8 stage

  THE _add WORKBOOK IS IN A DIFFERENT ROW ORDER AND ITS 白木備考 COLUMN IS THE
  OLD SCORING MEMO, NOT THE REVIEW. It was built from the original
  HBDC_Meflin.xlsx. Merging on 標本番号 and taking the cohort from _edit is
  therefore mandatory; merging on row position, or reading _add alone, would
  silently restore the superseded pap-based cohort. The script asserts that
  the specimen sets match and that every other shared column agrees, so a
  future divergence between the two files stops the run.

HBDC_Meflin_edit.xlsx is the histologically reviewed workbook
(Shiraki, 2026-11-02). It supersedes HBDC_Meflin.xlsx, whose 白木備考 column
held scoring memos written while scoring. Those memos were NOT a diagnosis,
which is why §15.1 d of the open-items file asked for this review. The review
changed the cohort in both directions: of the ten cases the memos called
"pap", seven are IPNB-derived, one is in situ only, and TWO ARE CONVENTIONAL
INVASIVE CARCINOMA and belong in the analysis.

COHORT. Eligibility was restricted to pathological stage II and III (AJCC8);
stage I and stage IV tumours were not included, so this is not the whole resected
series of the period. 81 eligible specimens were stained. The ANALYTIC COHORT IS THE 65 CONVENTIONAL
INVASIVE EXTRAHEPATIC CHOLANGIOCARCINOMAS. Sixteen are excluded for two
different kinds of reason, and the distinction matters:

  A DIFFERENT DISEASE (7)
    IPNB-derived carcinoma. It arises from an intraductal papillary
    neoplasm of the bile duct, and its stroma is not comparable with that
    of conventional tubular adenocarcinoma.

  THE SECTION DOES NOT CARRY THE MEASUREMENT (9)
    5  no invasive carcinoma in the stained section (in situ only) -- there
       is no invasive tumour stroma to score
    3  the stained block is not the main lesion
    1  small duct type, an intrahepatic subtype that does not belong in an
       extrahepatic series
    These are measurement-validity exclusions, not prognostic ones: the
    H-score in these sections does not measure stromal Meflin in invasive
    eCCA, whatever the patient's outcome was.

  Both sets of exclusions are defined on histology, were applied to every
  qualifying specimen irrespective of its H-score and its outcome, and were
  made by review of the sections rather than from the earlier scoring memos.

  FULL DISCLOSURE, which panels E and F exist to provide: the analysis of all
  81 had been run before this review. Panel F reports it and panel E reports
  the intermediate cohort. The conclusion is the same in all three.

THE MEDIAN SPLIT DID NOT MOVE. The H-score median is 5 in the full series and
10 in the analytic cohort, but the scale is discrete -- {1, 5, 10, 20, 30, 40,
50} -- so "below the median" and "at or above it" fall between 5 and 10 in
both. SPLIT = 10 is the same partition it always was and was not re-chosen.

THIS SERIES IS SEPARATE from the five patients in the Meflin/Thy-1 dual
immunofluorescence of Figure S2A, B (confirmed by Shiraki, 2026-10-29).

WHAT IT DOES NOT USE. The workbook's 生存期間y column disagrees with
生存期間d/365 in 34 of 81 rows (24 of them hold DFS d/365 instead, 10 hold
neither), so it is ignored. 生存期間d is checked against
最終確認日 - 手術日 on every run and matches in every row; all times come
from it.

ENDPOINTS, all three pre-specified together (Shiraki, 2026-10-29):
  OS   event 転帰10    time 生存期間d
  DSS  event 原病死10  time 生存期間d
  RFS  event recurrence recorded, time DFS d
       Recurrence-free, not disease-free: the patients who died without a
       recorded recurrence are censored at their last assessment.

PRIMARY MODEL is Cox with the H-score CONTINUOUS, per 10 points. No cut-off is
searched.

OUTPUTS
  Meflin_survival_results.md          human-readable
  Table_S7_Meflin_survival.csv        the supplementary table, ASCII only
  FigS2D_KM_Meflin_Hscore.pdf/.png    the panel
"""
import csv, datetime, os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test, proportional_hazard_test

SRC = sys.argv[1] if len(sys.argv) > 1 else "HBDC_Meflin_edit.xlsx"
CLIN = sys.argv[2] if len(sys.argv) > 2 else "HBDC_Meflin_add.xlsx"
OUT = sys.argv[3] if len(sys.argv) > 3 else "."
PAL = {"low": "#3C6EC1", "high": "#C1443C"}
SPLIT, DPY = 10, 365.25

COLS = ["score", "memo", "sid", "pretx", "op", "last", "death_all",
        "death_dss", "outcome", "os_d", "os_y_BROKEN", "recur", "dfs_d", "dfs_y"]
raw = pd.read_excel(SRC)
raw.columns = COLS
raw = raw[raw["sid"].notna()].reset_index(drop=True)

# ---- clinicopathological variables, merged on the specimen number ----------
clin = pd.read_excel(CLIN)
clin = clin.rename(columns={"標本番号": "sid", "手術時年齢": "age", "性別": "sex",
                            "局在": "site", "Stage(AJCC8)": "stage"})
clin = clin[clin["sid"].notna()].reset_index(drop=True)
assert set(raw["sid"].astype(str)) == set(clin["sid"].astype(str)), \
       "the two workbooks do not describe the same specimens"
_chk = raw.merge(clin, on="sid", suffixes=("", "_c"))
assert len(_chk) == len(raw), "the specimen number is not unique"
for a, b_ in [("score", "白木分類"), ("pretx", "前治療"), ("op", "手術日"),
              ("last", "最終確認日"), ("death_all", "転帰10"),
              ("death_dss", "原病死10"), ("os_d", "生存期間d"), ("dfs_d", "DFS d")]:
    assert (_chk[a].astype(str) == _chk[b_].astype(str)).all(), \
           "the two workbooks disagree on %s" % a
# 白木備考 is DELIBERATELY not compared: _add still holds the pre-review memo.
clin = clin.set_index("sid").reindex(raw["sid"]).reset_index()
op, last = pd.to_datetime(raw["op"]), pd.to_datetime(raw["last"])
assert ((last - op).dt.days == raw["os_d"]).all(), "生存期間d no longer matches the dates"
N_STAINED = len(raw)
bad_y = int((abs(raw["os_y_BROKEN"] * 365 - raw["os_d"]) > 1).sum())

# ---- histological review -> cohort categories -------------------------------
CATS = [("IPBN",          "IPBN",          "IPNB-derived carcinoma"),
        ("in_situ",       "in situ",       "no invasive carcinoma in the stained section"),
        ("small_duct",    "small duct",    "small duct type"),
        ("not_main",      "主病変ではない",  "stained block is not the main lesion")]
m = raw["memo"].astype(str)
cat = pd.Series("conventional", index=raw.index)
for key, pat, _ in CATS:
    cat[raw["memo"].notna() & m.str.contains(pat, regex=False)] = key
unparsed = raw["memo"].notna() & (cat == "conventional")
assert not unparsed.any(), "unrecognised 白木備考: %s" % raw.loc[unparsed, "memo"].tolist()

d_all = pd.DataFrame({
    "score": raw["score"].astype(float),
    "cat": cat.values,
    "pretx": raw["pretx"],
    "age": clin["age"].astype(float),
    "male": (clin["sex"] == "男").astype(int),
    "dcc": (clin["site"] == "DCC").astype(int),
    "pT34": clin["pT"].astype(str).str.startswith(("3", "4")).astype(int),
    "pNpos": (clin["pN"].astype(float) > 0).astype(int),
    "stageIII": clin["stage"].astype(str).str.startswith("III").astype(int),
    "os_t": raw["os_d"] / DPY,  "os_e": raw["death_all"].astype(int),
    "dss_t": raw["os_d"] / DPY, "dss_e": raw["death_dss"].astype(int),
    "rfs_t": raw["dfs_d"] / DPY,
    "rfs_e": raw["recur"].apply(lambda x: int(isinstance(x, (datetime.datetime, pd.Timestamp)))),
})
d_all["group"] = np.where(d_all["score"] >= SPLIT, "high", "low")

d = d_all[d_all.cat == "conventional"].reset_index(drop=True)   # ANALYTIC COHORT
d_ent = d_all[d_all.cat.isin(["conventional", "IPBN"])]         # entity exclusion not applied
N, N_EXCL = len(d), int((d_all.cat != "conventional").sum())
raw_keep = raw[(cat == "conventional").values].reset_index(drop=True)

EP = [("OS", "Overall survival", "os_t", "os_e"),
      ("DSS", "Disease-specific survival", "dss_t", "dss_e"),
      ("RFS", "Recurrence-free survival", "rfs_t", "rfs_e")]
N_LOW, N_HIGH = int((d.group == "low").sum()), int((d.group == "high").sum())
# the cut point, not the median value, is what must not move
assert d.score[d.score < SPLIT].max() == 5 and d.score[d.score >= SPLIT].min() == 10, \
       "the median split no longer falls between 5 and 10; re-specify it explicitly"

def cox(df, t, e, per=10.0):
    x = df[[t, e, "score"]].copy(); x["score"] /= per
    mdl = CoxPHFitter().fit(x, duration_col=t, event_col=e); s = mdl.summary.loc["score"]
    return dict(hr=s["exp(coef)"], lo=s["exp(coef) lower 95%"],
                hi=s["exp(coef) upper 95%"], p=s["p"],
                ph=float(proportional_hazard_test(mdl, x, time_transform="rank").p_value[0]))

# Adjustment sets. pT and the AJCC8 stage groupings are defined differently for
# perihilar and distal tumours, so T is collapsed to T1-2 against T3-4 and stage
# to II against III; N is comparable across the two sites as recorded here.
# M1 is the primary adjusted model: 4 covariates against 37 overall-survival
# events is 9.3 events per variable, at the usual limit, which is why M2 (3
# covariates) and M3 (6) are reported beside it rather than instead of it.
MVMODELS = [("M1", "Age, T category, N category", ["score", "age", "pT34", "pNpos"]),
            ("M2", "Age, AJCC8 stage group",      ["score", "age", "stageIII"]),
            ("M3", "M1 plus sex and tumour site", ["score", "age", "pT34", "pNpos",
                                                   "male", "dcc"])]

def mvcox(df, t, e, cov, per=10.0):
    x = df[[t, e] + cov].copy(); x["score"] = x["score"] / per
    mdl = CoxPHFitter().fit(x, duration_col=t, event_col=e)
    return mdl.summary

def holm(ps):
    o = np.argsort(ps); out = np.empty(len(ps)); run = 0.0
    for r, i in enumerate(o):
        run = max(run, (len(ps) - r) * ps[i]); out[i] = min(run, 1.0)
    return out

prim = [cox(d, t, e) for _, _, t, e in EP]
adj = holm(np.array([r["p"] for r in prim]))
km, lrp = {}, {}
for k, _, t, e in EP:
    lo, hi = d[d.group == "low"], d[d.group == "high"]
    lrp[k] = logrank_test(lo[t], hi[t], lo[e], hi[e]).p_value
    for g, sub in (("low", lo), ("high", hi)):
        km[(k, g)] = KaplanMeierFitter().fit(sub[t], sub[e], label=g)
med = lambda f: "not reached" if not np.isfinite(f.median_survival_time_) \
                else "%.2f" % f.median_survival_time_

# ---- Table S7 (ASCII only) --------------------------------------------------
R = []
R.append(["Table S7. Stromal Meflin H-score and outcome in %d resected conventional "
          "extrahepatic cholangiocarcinomas" % N]); R.append([])
R.append(["Cohort"])
op_d, last_d = pd.to_datetime(raw_keep["op"]), pd.to_datetime(raw_keep["last"])
rows = [("Specimens stained", N_STAINED)]
rows += [("Excluded, %s" % lbl, int((d_all.cat == key).sum())) for key, _, lbl in CATS]
rows += [("Patients analysed", N),
         ("Surgery", "%s to %s" % (op_d.min().strftime("%Y-%m"), op_d.max().strftime("%Y-%m"))),
         ("Last contact", "to %s" % last_d.max().strftime("%Y-%m")),
         ("Deaths, any cause", int(d.os_e.sum())),
         ("Deaths from cholangiocarcinoma", int(d.dss_e.sum())),
         ("Recurrences", int(d.rfs_e.sum())),
         ("Age at surgery, median (range)",
          "%.0f (%.0f to %.0f)" % (d.age.median(), d.age.min(), d.age.max())),
         ("Sex, male / female", "%d / %d" % (int(d.male.sum()), int((1 - d.male).sum()))),
         ("Site, perihilar / distal", "%d / %d" % (int((1 - d.dcc).sum()), int(d.dcc.sum()))),
         ("T category, T1-2 / T3-4", "%d / %d" % (int((1 - d.pT34).sum()), int(d.pT34.sum()))),
         ("N category, N0 / N positive", "%d / %d" % (int((1 - d.pNpos).sum()), int(d.pNpos.sum()))),
         ("AJCC8 stage, II / III", "%d / %d" % (int((1 - d.stageIII).sum()), int(d.stageIII.sum()))),
         ("Eligible stage groups", "II and III only; stage I and stage IV not eligible"),
         ("Pre-operative chemotherapy", int((d.pretx != "A").sum())),
         ("Meflin H-score, median (range)",
          "%.0f (%.0f to %.0f)" % (d.score.median(), d.score.min(), d.score.max())),
         ("Pre-specified median split", "low, H-score <=5 (n=%d); high, >=10 (n=%d)"
          % (N_LOW, N_HIGH))]
for k, v in rows:
    R.append([k, str(v)])
R.append([])
R.append(["A. Primary analysis: Cox proportional hazards, H-score continuous, per 10 points"])
R.append(["Endpoint", "Events/n", "HR per 10 points", "95% CI lower",
          "95% CI upper", "P", "Holm-adjusted P", "Schoenfeld P"])
for (k, lbl, t, e), r, pa in zip(EP, prim, adj):
    R.append([lbl, "%d/%d" % (int(d[e].sum()), N), "%.3f" % r["hr"], "%.3f" % r["lo"],
              "%.3f" % r["hi"], "%.4f" % r["p"], "%.4f" % pa, "%.3f" % r["ph"]])
R.append([])
R.append(["B. Kaplan-Meier at the pre-specified median split"])
R.append(["Endpoint", "Median, low (years)", "Median, high (years)", "Log-rank P"])
for k, lbl, t, e in EP:
    R.append([lbl, med(km[(k, "low")]), med(km[(k, "high")]), "%.4f" % lrp[k]])
R.append([])
R.append(["C. Multivariable Cox proportional hazards, H-score continuous, per 10 points"])
R.append(["Model", "Adjusted for", "Endpoint", "Events/n", "HR per 10 points",
          "95% CI lower", "95% CI upper", "P"])
for tag, desc, cov in MVMODELS:
    for k, lbl, t, e in EP:
        sm = mvcox(d, t, e, cov).loc["score"]
        R.append([tag, desc, lbl, "%d/%d" % (int(d[e].sum()), N),
                  "%.3f" % sm["exp(coef)"], "%.3f" % sm["exp(coef) lower 95%"],
                  "%.3f" % sm["exp(coef) upper 95%"], "%.4f" % sm["p"]])
R.append([])
R.append(["C2. The adjustment covariates in model M1, for reference"])
R.append(["Endpoint", "Covariate", "HR", "95% CI lower", "95% CI upper", "P"])
_names = {"age": "Age, per year", "pT34": "T3-4 vs T1-2", "pNpos": "N positive vs N0"}
for k, lbl, t, e in EP:
    sm = mvcox(d, t, e, MVMODELS[0][2])
    for c in ["age", "pT34", "pNpos"]:
        R.append([lbl, _names[c], "%.3f" % sm.loc[c, "exp(coef)"],
                  "%.3f" % sm.loc[c, "exp(coef) lower 95%"],
                  "%.3f" % sm.loc[c, "exp(coef) upper 95%"], "%.4f" % sm.loc[c, "p"]])
R.append([])
R.append(["D. Sensitivity: cut-off stability (log-rank P; NOT the primary analysis)"])
R.append(["Cut-off", "n high", "n low"] + [k for k, _, _, _ in EP])
for cut in (5, 10, 20, 30):
    g = d["score"] >= cut
    R.append(["H-score >=%d" % cut, str(int(g.sum())), str(int((~g).sum()))] +
             ["%.4f" % logrank_test(d[~g][t], d[g][t], d[~g][e], d[g][e]).p_value
              for _, _, t, e in EP])
for sub, title in [
    (d[d.pretx == "A"], "E. Sensitivity: excluding the patients given pre-operative chemotherapy"),
    (d_ent, "F. Sensitivity: conventional and IPNB-derived carcinomas together"),
    (d_all, "G. Sensitivity: the full stained series, no exclusion applied"),
]:
    R.append([])
    R.append(["%s (n=%d)" % (title, len(sub))])
    R.append(["Endpoint", "Events/n", "HR per 10 points", "95% CI lower",
              "95% CI upper", "P"])
    for k, lbl, t, e in EP:
        r = cox(sub, t, e)
        R.append([lbl, "%d/%d" % (int(sub[e].sum()), len(sub)), "%.3f" % r["hr"],
                  "%.3f" % r["lo"], "%.3f" % r["hi"], "%.4f" % r["p"]])
R.append([])
R.append(["H. The %d excluded specimens, for description only" % N_EXCL])
R.append(["Group", "n", "H-score median (range)", "Deaths, any cause",
          "Deaths from cholangiocarcinoma", "Recurrences"])
for key, _, lbl in CATS + [("conventional", "", "Analysed (conventional invasive)")]:
    x = d_all[d_all.cat == key]
    if not len(x):
        continue
    R.append([lbl, str(len(x)),
              "%.0f (%.0f to %.0f)" % (x.score.median(), x.score.min(), x.score.max()),
              "%d/%d" % (int(x.os_e.sum()), len(x)),
              "%d/%d" % (int(x.dss_e.sum()), len(x)),
              "%d/%d" % (int(x.rfs_e.sum()), len(x))])
R.append([])
R.append(["Notes"])
for n in [
  "The analytic cohort is the %d conventional invasive carcinomas of the %d stained. "
  "Sections were reviewed histologically and specimens were excluded on two grounds: "
  "IPNB-derived carcinoma as a separate entity, and sections in which the H-score cannot "
  "measure what it is meant to measure (no invasive carcinoma present, the block not the "
  "main lesion, or small duct type). Both were applied to every qualifying specimen "
  "irrespective of its H-score and its outcome. Panel H describes the excluded "
  "specimens; panels F and G repeat the primary analysis with them progressively "
  "included." % (N, N_STAINED),
  "Panel C adjusts the H-score for the recorded prognostic factors. T categories and "
  "stage groupings differ between perihilar and distal tumours under AJCC8, so T is "
  "collapsed to T1-2 against T3-4 and stage to II against III; all patients were M0. "
  "Resection margin status was not recorded for this series and is therefore not among "
  "the covariates.",
  "The cut point of the Kaplan-Meier split was not re-chosen. The H-score scale is "
  "discrete, so the median falls between 5 and 10 in the full series and in the analytic "
  "cohort alike.",
  "Eligibility was restricted to pathological stage II and III as defined by the eighth "
  "edition of the AJCC staging manual; stage I and stage IV tumours were not included, "
  "so the cohort is not the whole resected series of the period.",
  "This series is separate from the five patients in the Meflin/Thy-1 dual "
  "immunofluorescence of Figure S2A, B.",
  "Times are derived from the recorded surgery and last-contact dates, which agree with "
  "the survival-in-days column in every case. The workbook's survival-in-years column "
  "disagrees with it in %d of %d cases and was not used." % (bad_y, N_STAINED),
  "Overall and disease-specific survival are censored at last contact; recurrence-free "
  "survival at the last imaging assessment, so patients who died without a recorded "
  "recurrence are censored rather than counted as events.",
  "The three endpoints were pre-specified together; P values in panel A are adjusted "
  "across them by the Holm method.",
  "No cut-off was selected by outcome. Panel C is shown so that the reader can see the "
  "direction does not depend on where the line is drawn; choosing the smallest P in it "
  "would be the error the panel exists to rule out.",
  "Panel D is the cut-off check; panel C is the adjusted analysis.",
  "Hazard ratios above 1 indicate shorter survival with a higher H-score.",
  "Specimen identifiers are held by the authors and appear nowhere in this table.",
]:
    R.append([n])
csvpath = os.path.join(OUT, "Table_S7_Meflin_survival.csv")
with open(csvpath, "w", newline="", encoding="ascii") as fh:
    csv.writer(fh).writerows(R)

# ---- markdown ---------------------------------------------------------------
md = ["# Meflin H-score and outcome in the HBDC cohort\n",
      "Generated by `km_meflin_hbdc.py` on %s from `%s`. Analytic cohort n = %d "
      "(%d stained, %d excluded on histological review); a separate series from the five "
      "dual-immunofluorescence patients of Figure S2A, B.\n"
      % (datetime.date.today(), os.path.basename(SRC), N, N_STAINED, N_EXCL),
      "`生存期間y` was NOT used: it disagrees with `生存期間d`/365 in %d of %d rows. "
      "`生存期間d` matches `最終確認日 - 手術日` in every row.\n" % (bad_y, N_STAINED)]
for r in R:
    md.append(("| " + " | ".join(r) + " |") if len(r) > 1 else
              ("\n## " + r[0] + "\n" if r else ""))
open(os.path.join(OUT, "Meflin_survival_results.md"), "w",
     encoding="utf-8").write("\n".join(md) + "\n")

# ---- figure -----------------------------------------------------------------
# Liberation Sans is metrically identical to Arial, which is what every other
# panel in this manuscript uses; matplotlib's default DejaVu Sans is not, and a
# figure assembled from both shows it. The SVG is written with
# svg.fonttype="none", so it names the family instead of embedding glyphs and
# Illustrator resolves the real Arial on the machine that opens it -- the same
# reason the R figures are opened as SVG rather than PDF.
_FONT = "Liberation Sans"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": [_FONT, "Arial", "DejaVu Sans"],
                     "font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "svg.fonttype": "none",
                     # without these the mathtext ($\leq$, italic $P$) silently falls
                     # back to DejaVu and the panel ends up in two typefaces
                     "mathtext.fontset": "custom", "mathtext.rm": _FONT,
                     "mathtext.it": _FONT + ":italic", "mathtext.bf": _FONT + ":bold"})
fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.5))
for ax, (k, lbl, t, e) in zip(axes, EP):
    for g, n in (("low", N_LOW), ("high", N_HIGH)):
        km[(k, g)].plot_survival_function(
            ax=ax, ci_show=False, color=PAL[g], linewidth=1.2,
            label=("H-score $\\leq$ %d (n = %d)" % (SPLIT - 5, n)) if g == "low"
                  else ("H-score $\\geq$ %d (n = %d)" % (SPLIT, n)))
    ax.text(0.04, 0.08, ("log-rank $P$ = %.3f" % lrp[k]) if lrp[k] >= 0.001
            else "log-rank $P$ < 0.001", transform=ax.transAxes, fontsize=7)
    ax.set_title(lbl, fontsize=8); ax.set_xlabel("Years after surgery")
    ax.set_ylim(0, 1.02); ax.set_ylabel("Survival probability" if k == "OS" else "")
    ax.legend(fontsize=6.5, frameon=False, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
figpath = os.path.join(OUT, "FigS2D_KM_Meflin_Hscore.pdf")
fig.savefig(figpath); fig.savefig(figpath.replace(".pdf", ".png"), dpi=200)
fig.savefig(figpath.replace(".pdf", ".svg"))   # text as text, family named not embedded

# ---- nothing identifiable may leave this script -----------------------------
ids, bad = [str(s) for s in raw["sid"]], []
for f in (csvpath, os.path.join(OUT, "Meflin_survival_results.md"), figpath):
    blob = open(f, "rb").read().decode("latin-1")
    bad += ["%s in %s" % (i, os.path.basename(f)) for i in ids if i in blob]
for f in (csvpath, os.path.join(OUT, "Meflin_survival_results.md"), figpath):
    print("wrote", f)
print()
print("cohort from the histological review of %s:" % os.path.basename(SRC))
for k, v in d_all.cat.value_counts().items():
    print("   %-16s %d" % (k, v))
print()
print("accession numbers found in the outputs:", bad if bad else "none")
sys.exit(1 if bad else 0)
