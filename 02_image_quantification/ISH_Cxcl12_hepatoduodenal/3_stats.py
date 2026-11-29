#!/usr/bin/env python3
"""Animal-level comparison of Cxcl12 density between compartments.

Fields within an animal are not independent, so each animal contributes one
pair: its signals and its area summed across its own fields, which weights a
field by how much tissue it actually contributed instead of letting a field
with 0.002 mm2 of duct count as much as one with 0.034.

Two tests are reported, and the difference between them is the point. The
paired t-test on rates is what the paper uses elsewhere (Figure 1D, E). The
test on log ratios matches how the quantity behaves -- a density ratio is
multiplicative -- but one animal has zero signals in its biliary area, so a
log needs a continuity correction, and a result that depends on that choice
has to be labelled as the sensitivity analysis it is.
"""
import json
from collections import defaultdict
import numpy as np
from scipy import stats

rows = json.load(open("output/Cxcl12_efi_counts.json"))
agg = defaultdict(lambda: defaultdict(float))
for r in rows:
    m = r["mouse"]
    for c in ("biliary", "stroma", "excluded"):
        agg[m][c + "_dots"] += r[c + "_dots"]
        agg[m][c + "_mm2"] += r[c + "_mm2"]
        agg[m]["n"] = agg[m]["n"]
    agg[m]["fields"] += 1

mice = sorted(agg)
print("per animal (fields pooled within the animal):")
bil, stro = [], []
for m in mice:
    a = agg[m]
    b = a["biliary_dots"] / a["biliary_mm2"]
    s = a["stroma_dots"] / a["stroma_mm2"]
    bil.append(b); stro.append(s)
    print("  mouse %d  %d field%s | biliary %5.0f/mm2 (%2d dots, %.4f mm2) | "
          "stroma %6.0f/mm2 (%3d dots, %.4f mm2) | ratio %s"
          % (m, a["fields"], "" if a["fields"] == 1 else "s", b,
             a["biliary_dots"], a["biliary_mm2"], s, a["stroma_dots"],
             a["stroma_mm2"], ("%.1f" % (s / b)) if b else "inf"))

bil, stro = np.array(bil), np.array(stro)
t, p = stats.ttest_rel(stro, bil)
print("\npaired t-test on rates, n = %d animals: t = %.3f, p = %.4f" % (len(bil), t, p))
print("  mean biliary %.0f/mm2, mean stroma %.0f/mm2, mean difference %.0f/mm2"
      % (bil.mean(), stro.mean(), (stro - bil).mean()))

# sensitivity: log ratio with a half-signal correction where a count is zero
bc = []
for m in mice:
    a = agg[m]
    d = a["biliary_dots"] if a["biliary_dots"] else 0.5
    bc.append(d / a["biliary_mm2"])
lr = np.log(stro / np.array(bc))
t2, p2 = stats.ttest_1samp(lr, 0.0)
print("sensitivity, one-sample t on log ratio (0.5-signal correction where "
      "zero): t = %.2f, p = %.4f, geometric mean ratio %.1f"
      % (t2, p2, np.exp(lr.mean())))

w, pw = stats.wilcoxon(stro, bil)
print("Wilcoxon signed-rank, n = %d: p = %.4f (the floor for n = 4 is 0.125)"
      % (len(bil), pw))

tb = sum(r["biliary_dots"] for r in rows); ab = sum(r["biliary_mm2"] for r in rows)
ts = sum(r["stroma_dots"] for r in rows); a_s = sum(r["stroma_mm2"] for r in rows)
print("\npooled across all fields (descriptive only, fields are not independent):")
print("  biliary %d signals / %.4f mm2 = %.0f per mm2" % (tb, ab, tb / ab))
print("  stroma  %d signals / %.4f mm2 = %.0f per mm2  ratio %.1f"
      % (ts, a_s, ts / a_s, (ts / a_s) / (tb / ab)))
print("  every field runs the same way: %d of %d"
      % (sum(1 for r in rows if r["stroma_per_mm2"] > r["biliary_per_mm2"]), len(rows)))

# A framing with no zero in it: within the ligament, what share of the signals
# falls in the stroma, against the share of the area the stroma occupies? Both
# are proportions of the same animal's own ligament, so the pair is natural,
# nothing has to be corrected, and an animal with no biliary signal is handled
# like any other.
print("\nshare of the ligament's signals in the stroma vs share of its area:")
ps, pa = [], []
for m in mice:
    a = agg[m]
    sig = a["stroma_dots"] / (a["stroma_dots"] + a["biliary_dots"])
    ar = a["stroma_mm2"] / (a["stroma_mm2"] + a["biliary_mm2"])
    ps.append(sig); pa.append(ar)
    print("  mouse %d  signals %5.1f%%   area %5.1f%%   difference %+5.1f points"
          % (m, 100 * sig, 100 * ar, 100 * (sig - ar)))
ps, pa = np.array(ps), np.array(pa)
t3, p3 = stats.ttest_rel(ps, pa)
print("  paired t-test, n = %d animals: t = %.2f, p = %.4f; mean excess "
      "%.1f percentage points" % (len(ps), t3, p3, 100 * (ps - pa).mean()))
