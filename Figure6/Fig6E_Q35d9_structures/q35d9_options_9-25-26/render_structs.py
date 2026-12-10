"""Render WT d9 / Q35 d9 PK-accessibility maps on the Fig 2/6 structures (open-source PyMOL).

usage: python render_structs.py <complex> [size]
views: wtd9, q35d9, novelty, direct  (+ mask_new: flat ID colours of Q35-new regions, for callout anchors)
Camera = the ChimeraX `view matrix camera` of fig2_structures_3comparisons.py.
"""
import json, sys, os, colorsys
import numpy as np
from PIL import Image
from pymol import cmd
sys.path.insert(0, os.getcwd())
import render_lib as RL

C = sys.argv[1]
SIZE = int(sys.argv[2]) if len(sys.argv) > 2 else 1100
D = json.load(open("handoff/struct_views.json"))[C]
OUTD = "struct_renders"; os.makedirs(OUTD, exist_ok=True)

PURPLE, BLUE = "0x800080", "0x00AEEF"
PALE_PU, PALE_BL = "0xD9BCDD", "0xA8DEF3"
LOST = "0xD8CBA8"


def mix_white(hexs, f=0.55):
    h = hexs.replace("#", "").replace("0x", "")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    r, g, b = (int(v + (255 - v) * f) for v in (r, g, b))
    return f"0x{r:02X}{g:02X}{b:02X}"


cmd.reinitialize()
cmd.set("max_threads", 10)
cmd.load(f"pdb/{D['pdb']}.cif", "m")
cmd.remove("solvent or hydro or inorganic")
RL.to_camera_frame("m", D["cam"])
cmd.hide("everything")

NAMED = {"lightblue": "ADD8E6", "pink": "FFC0CB", "white": "FFFFFF", "black": "000000", "red": "FF0000",
         "purple": "800080"}


def base_colours():
    """pale version of the ChimeraX header colouring"""
    cmd.color("0xEEEEEE", "m")
    for l in D["header"]:
        t = l.split()
        if not t: continue
        if t[0] == "color" and t[1].startswith("#1/"):
            sel = "chain " + t[1][3:].replace(",", "+")
            col = t[2]
            col = col if col.startswith("#") else "#" + NAMED.get(col, "CCCCCC")
            cmd.color(mix_white(col, 0.55), f"m and {sel}")
    if C == "proteasome":
        for sel, col in (("chain A+B+C+D+E+F", "#e67e22"),
                         ("chain U+V+W+X+Y+Z+a+b+c+d+e+f", "#7f8c8d"),
                         ("chain g+G+h+H+i+I+j+J+k+K+l+L+m+M", "#66BB6A"),
                         ("chain n+N+o+O+p+P+q+Q+r+R+s+S+t+T", "#f8c291")):
            cmd.color(mix_white(col, 0.60), f"m and {sel}")
        cmd.color("red", "m and chain u+v")
    if C == "ribosome":
        cmd.color("white", "m")
        s40 = ("RA RB RC RD RE RF RG RH RI RJ RK RL RN RO RP RQ RR RS RT RU RV RW RX RY RZ Ra Rb Rc Rd Re Rf Rg Rh "
               "SA SB SC SD SE SF SG SH SI SJ SK SL SN SO SP SQ SR SS ST SU SV SW SX SY SZ Sa Sb Sc Sd Se Sg").split()
        cmd.color("0xCFE9F3", "m and chain " + "+".join(s40))
        cmd.color("0xF7CAD5", "m and chain " + "+".join("LZ RD RA RE RU RV Rg SH SR Sb Sg".split()))
    if C == "TRiC":
        cmd.color("0x303030", "m and chain A")


if C == "ribosome":
    cmd.show("spheres", "m")
    cmd.set("sphere_scale", 1.0)
else:
    cmd.show("surface", "m and polymer")
    if C == "proteasome":
        cmd.hide("surface", "m and chain u+v")
        cmd.show("spheres", "m and chain u+v")
RL.style(outline=True)
if C == "ribosome":
    cmd.set("ray_trace_mode", 0)
RL.frame_view("m", buffer=3)
cmd.viewport(SIZE, SIZE)


def sel_of(r):
    return f"(m and chain {r['chain']} and resi {r['resi']})"


COL = {"purple": PURPLE, "blue": BLUE, "shared_purple": PALE_PU, "shared_blue": PALE_BL,
       "new_purple": PURPLE, "new_blue": BLUE, "lost": LOST}


def paint(view):
    base_colours()
    items = D["views"][view]
    order = {"lost": 0, "shared_blue": 1, "shared_purple": 2, "blue": 3, "new_blue": 3, "purple": 4, "new_purple": 4}
    for r in sorted(items, key=lambda x: order[x["code"]]):
        cmd.color(COL[r["code"]], sel_of(r))


views = sys.argv[3].split(",") if len(sys.argv) > 3 else ["wtd9", "q35d9", "novelty", "direct", "novelty_back", "wtd9_back", "q35d9_back"]
FRONT = cmd.get_view()
cmd.turn("y", 180)
BACK = cmd.get_view()
cmd.set_view(FRONT)
for v in views:
    cmd.set_view(BACK if v.endswith("_back") else FRONT)
    paint(v.replace("_back", ""))
    cmd.png(f"{OUTD}/{C}_{v}.png", width=SIZE, height=SIZE, ray=1)
    print("rendered", v, flush=True)

# ---- flat ID mask for the Q35-new segments (anchor points for call-outs) ----
segs = D["segs"]
cmd.color("white", "m")
cmap = {}
for i, sg in enumerate(segs):
    h = (i * 0.61803) % 1.0
    rr, gg, bb = colorsys.hsv_to_rgb(h, 1.0, 0.45 + 0.55 * ((i // 5) % 2))
    rgb = tuple(int(round(x * 255)) for x in (rr, gg, bb))
    while rgb in cmap.values():
        rgb = (rgb[0], (rgb[1] + 11) % 256, (rgb[2] + 7) % 256)
    cmap[i] = rgb
    cmd.set_color(f"idc{i}", [x / 255 for x in rgb])
    cmd.color(f"idc{i}", sel_of(sg))
for s_, v_ in (("ambient", 1.0), ("direct", 0.0), ("reflect", 0.0), ("specular", 0), ("ray_shadows", 0),
               ("antialias", 0), ("ray_trace_mode", 0), ("light_count", 1)):
    cmd.set(s_, v_)
OUTA = dict(size=SIZE)
for side, vw in (("front", FRONT), ("back", BACK)):
    cmd.set_view(vw)
    fn = f"{OUTD}/{C}_mask_new{'' if side == 'front' else '_back'}.png"
    cmd.png(fn, width=SIZE, height=SIZE, ray=1)
    img = np.asarray(Image.open(fn).convert("RGB")).astype(int)
    anchors = {}
    for i, rgb in cmap.items():
        m = (np.abs(img - np.array(rgb)).sum(axis=2) <= 3)
        ys, xs = np.nonzero(m)
        if len(xs):
            cx, cy = xs.mean(), ys.mean()
            j = np.argmin((xs - cx) ** 2 + (ys - cy) ** 2)
            anchors[i] = dict(x=int(xs[j]), y=int(ys[j]), n_px=int(len(xs)))
        else:
            anchors[i] = dict(x=None, y=None, n_px=0)
    OUTA[side] = anchors
    print("anchors", side, len(anchors), sum(1 for a in anchors.values() if a["n_px"]), flush=True)
json.dump(OUTA, open(f"{OUTD}/{C}_anchors.json", "w"), indent=1)
