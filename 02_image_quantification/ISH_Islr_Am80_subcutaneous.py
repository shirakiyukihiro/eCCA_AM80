
import tifffile, numpy as np, glob, os, csv, re
from skimage.color import rgb2hed
from skimage.measure import label, regionprops
from skimage.morphology import binary_closing, disk

d = os.environ.get("ISLR_TIF_DIR", "data/ISH_Islr_Am80_subcutaneous_tif")
# 45 bright-field RGB TIFFs named <GROUP>_Mouse<NN>_<FF>.tif (not distributed;
# available from the corresponding author on request)
fs = sorted(glob.glob(os.path.join(d, "*.tif")))
assert len(fs) == 45
UM_PER_PX = 50.0/264.0
FIELD_MM2 = (1920*UM_PER_PX)*(1440*UM_PER_PX)/1e6
MINS = [1, 3, 5, 10]
THR = 0.02
print("um/px %.5f  field %.6f mm2" % (UM_PER_PX, FIELD_MM2))
out = []
for f in fs:
    nm = os.path.basename(f)
    g, ms, fld = re.match(r"(AM80|DMSO)_Mouse(\d+)_(\d+)\.tif$", nm).groups()
    rgb = tifffile.imread(f).astype(np.float64)
    dab = rgb2hed(rgb/255.0)[:,:,2]
    bw = binary_closing(dab > THR, disk(1))
    areas = np.array([r.area for r in regionprops(label(bw))], dtype=float)
    rec = {"image": nm, "group": g, "mouse": "%s_M%s" % (g, ms), "field": int(fld),
           "field_mm2": round(FIELD_MM2, 6),
           "median_dot_px": round(float(np.median(areas)), 2) if areas.size else 0.0,
           "pos_area_pct": round(float(bw.sum())/bw.size*100, 5)}
    for m in MINS:
        n = int((areas >= m).sum())
        rec["n_dots_min%d" % m] = n
        rec["density_min%d" % m] = round(n/FIELD_MM2, 2)
    out.append(rec); print(nm, rec["n_dots_min3"], flush=True)
with open("output/ISH_Islr_Am80_subcutaneous.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
print("DONE")
