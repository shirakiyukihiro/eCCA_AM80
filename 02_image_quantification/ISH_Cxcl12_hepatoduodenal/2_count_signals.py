#!/usr/bin/env python3
"""Cxcl12 signals by compartment on the EFI frames, from the traced layers.

The masks were drawn on a 2048-wide canvas against a 4096-wide frame, so they
upsample by exactly 2 with no interpolation. Where biliary and exclude overlap,
biliary wins: a duct the author outlined is a duct.

A signal is a brown object of 0.4-2.5 um equivalent diameter -- brown meaning
the red channel runs ahead of the blue one, which haematoxylin never does --
and it is assigned to the compartment its centroid falls in.
"""
import glob, json, os, sys
import numpy as np
from PIL import Image
import scipy.ndimage as nd
Image.MAX_IMAGE_PIXELS = None

PX = 0.1725
EFI = os.environ.get("EFI_DIR", "data/Cxcl12_EFI_tif")
LV = os.environ.get("MASK_DIR", "output/Cxcl12_masks")
rows = []
for tif in sorted(glob.glob(EFI + "/*.tif")):
    stem = os.path.splitext(os.path.basename(tif))[0]
    a = np.asarray(Image.open(tif).convert("RGB")).astype(np.int16)
    H, W = a.shape[:2]
    R, G, B = a[..., 0], a[..., 1], a[..., 2]
    s = R + G + B
    glass = int(np.argmax(np.bincount((s // 3).ravel(), minlength=256)[150:]) + 150)
    tissue = (s // 3) < (glass - 12)

    def up(p):
        m = np.asarray(Image.open(p).convert("L")) > 128
        return np.kron(m, np.ones((2, 2), bool))[:H, :W]

    bil = up("%s/bil_%s.png" % (LV, stem))
    exc = up("%s/exc_%s.png" % (LV, stem)) & ~bil
    stroma = tissue & ~bil & ~exc

    chrom = (R - B > 18) & (s < 630) & (G - B > -10)
    lbl, k = nd.label(chrom)
    areas = np.bincount(lbl.ravel())
    dia = 2 * np.sqrt(np.maximum(areas, 0) / np.pi) * PX
    ids = np.nonzero((dia >= 0.4) & (dia <= 2.5))[0]; ids = ids[ids > 0]
    cen = np.array(nd.center_of_mass(chrom, lbl, ids)) if len(ids) else np.zeros((0, 2))
    yy = np.clip(cen[:, 0].astype(int), 0, H - 1) if len(cen) else np.array([], int)
    xx = np.clip(cen[:, 1].astype(int), 0, W - 1) if len(cen) else np.array([], int)

    mouse = int(stem.split("_")[1].replace("mouse", ""))
    r = dict(field=stem, mouse=mouse)
    for name, m in (("biliary", bil & tissue), ("stroma", stroma),
                    ("excluded", exc & tissue)):
        mm2 = m.sum() * PX * PX / 1e6
        d = int(m[yy, xx].sum()) if len(yy) else 0
        r[name + "_mm2"] = round(mm2, 5)
        r[name + "_dots"] = d
        r[name + "_per_mm2"] = round(d / max(mm2, 1e-9), 1)
    rows.append(r)
    print("  %-22s mouse %d | biliary %.4f mm2 %3d %6.0f/mm2 | stroma %.4f mm2 "
          "%3d %6.0f/mm2 | excluded %.4f mm2 %3d %6.0f/mm2"
          % (stem, mouse, r["biliary_mm2"], r["biliary_dots"], r["biliary_per_mm2"],
             r["stroma_mm2"], r["stroma_dots"], r["stroma_per_mm2"],
             r["excluded_mm2"], r["excluded_dots"], r["excluded_per_mm2"]))

json.dump(rows, open("output/Cxcl12_efi_counts.json", "w"), indent=1)
