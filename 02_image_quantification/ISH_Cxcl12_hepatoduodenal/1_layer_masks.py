#!/usr/bin/env python3
"""Render the traced layers as masks, tolerating whatever the editor named them.

One file came back with its outlines in a group Inkscape called "layer1"
rather than "exclude". Rather than guess from the name, the rule is positional:
the group holding the image is the image, the group called "biliary" is the
biliary area, and every other group that holds paths is exclude. Which group
each path ended up in is still what identifies it -- the names are only a
convenience -- and the check image lets a person confirm it before any number
is computed.
"""
import re, sys, pathlib, json
import numpy as np
from PIL import Image
from playwright.sync_api import sync_playwright

src = pathlib.Path(sys.argv[1]).resolve()
out = pathlib.Path(sys.argv[2]).resolve(); out.mkdir(parents=True, exist_ok=True)
t = src.read_text(encoding="utf-8", errors="replace")
W = int(float(re.search(r'\bwidth="([\d.]+)"', t).group(1)))
H = int(float(re.search(r'\bheight="([\d.]+)"', t).group(1)))

groups = []
for m in re.finditer(r'<g\b[^>]*\bid="([^"]+)"[^>]*>(.*?)</g>', t, re.S):
    gid, body = m.group(1), m.group(2)
    if "<image" in body:
        continue
    n = len(re.findall(r'<path\b', body))
    if n:
        groups.append((gid, n))
BIL = [g for g, _ in groups if g == "biliary"]
EXC = [g for g, _ in groups if g != "biliary"]


def paint(text, gid, style):
    m = re.search(r'(<g\b[^>]*\bid="%s"[^>]*>)(.*?)(</g>)' % re.escape(gid),
                  text, re.S)
    if not m:
        return text
    body = re.sub(r'\sstyle="[^"]*"', "", m.group(2))
    body = re.sub(r'<path\b', '<path style="%s" ' % style, body)
    return text[:m.start()] + m.group(1) + body + m.group(3) + text[m.end():]


def page(svgfile):
    p = out / "_p.html"
    p.write_text(
        '<!doctype html><meta charset="utf-8">'
        '<style>html,body{margin:0;padding:0;background:#000;overflow:hidden}'
        'img{display:block}</style>'
        '<img src="%s" width="%d" height="%d">' % (svgfile.as_uri(), W, H),
        encoding="utf-8")
    return p


HIDE = "display:none"
FILL = "fill:#ffffff;fill-opacity:1;stroke:none"
res = {"groups": dict(groups), "biliary_groups": BIL, "exclude_groups": EXC}
with sync_playwright() as pw:
    b = pw.chromium.launch()
    pg = b.new_page(viewport={"width": W, "height": H}, device_scale_factor=1)

    over = t
    for g in BIL:
        over = paint(over, g, "fill:none;stroke:#ff2d2d;stroke-width:4")
    for g in EXC:
        over = paint(over, g, "fill:none;stroke:#ff9000;stroke-width:4")
    f = out / ("_over_%s.svg" % src.stem); f.write_text(over, encoding="utf-8")
    pg.goto(page(f).as_uri()); pg.wait_for_timeout(450)
    pg.screenshot(path=str(out / ("check_%s.png" % src.stem)))

    nodata = re.sub(r'<image\b.*?(?:/>|</image>)', '', t, flags=re.S)
    for tag, want in (("bil", BIL), ("exc", EXC)):
        one = nodata
        for g, _ in groups:
            one = paint(one, g, FILL if g in want else HIDE)
        f = out / ("_one_%s_%s.svg" % (src.stem, tag))
        f.write_text(one, encoding="utf-8")
        pg.goto(page(f).as_uri()); pg.wait_for_timeout(300)
        png = out / ("%s_%s.png" % (tag, src.stem))
        pg.screenshot(path=str(png))
        a = np.asarray(Image.open(png).convert("L")) > 128
        Image.fromarray((a * 255).astype("uint8")).convert("1").save(png,
                                                                    optimize=True)
        res[tag] = round(a.sum() * (0.345 ** 2) / 1e6, 5)
    b.close()

print("  %-26s biliary %s %.4f mm2 | exclude %s %.4f mm2"
      % (src.stem, BIL, res["bil"], EXC, res["exc"]))
(out / ("layers_%s.json" % src.stem)).write_text(json.dumps(res, indent=1))
