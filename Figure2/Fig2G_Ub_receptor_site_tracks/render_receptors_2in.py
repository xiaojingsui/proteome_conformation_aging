"""RPN-1 / RPN-13 / RAD-23 receptor panel, exactly 2.00 in wide, 5 pt Arial.
Layout follows the DAF-21/HSP90 panel: rotated PK-accessibility y label with
labelled +/-1 ticks, site tracks with hit/total at right, a segmented domain
bar on a pale backbone, per-protein residue axis, legend at the foot."""
plt.close("all")
FS = 5.0                       # single type size for the whole panel
FW = 2.00                      # locked panel width
X0, W = 0.62, 1.14             # axes span; counts sit in the 0.24 in right gutter
ORDER3 = ["rpn-1", "rpn-13", "rad-23"]
DT = "disp \u226510 \u00c5"
TRK3 = {"rpn-1": ["T1 site", DT], "rpn-13": ["Pru loops"], "rad-23": []}
XLAB = {"rpn-1":  "RPN-1 residue (" + r"$\it{C.\ elegans}$" + ")",
        "rpn-13": "RPN-13 residue (" + r"$\it{C.\ elegans}$" + ")",
        "rad-23": "RAD-23 residue (" + r"$\it{C.\ elegans}$" + ")"}
YLAB = "PK accessibility\nlog$_2$(d9/d1)"
XLAB_H, H_LEG = 0.13, 0.28

FH = (sum(block_h(g, ipw, len(TRK3[g])) for g in ORDER3) + len(ORDER3) * XLAB_H
      + (len(ORDER3) - 1) * G_BLK + 0.06 + H_LEG)
TOP = FH - 0.03
mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["font.family"] = "Arial"
mpl.rcParams["mathtext.fontset"] = "custom"
mpl.rcParams["mathtext.rm"] = "Arial"
mpl.rcParams["mathtext.it"] = "Arial:italic"
mpl.rcParams["mathtext.bf"] = "Arial:bold"
fig = plt.figure(figsize=(FW, FH), dpi=300)

y = TOP
for g in ORDER3:
    y = draw(fig, g, X0, y, W, TRK3[g], ipw, S6, peps3, covered, lengths, FH, FW,
             tlab=FS, glab_fs=0, dlab_fs=FS, axlab_fs=FS, ylab=None, ytk=True,
             xlab=XLAB[g], xlab_h=XLAB_H) - G_BLK

strip_top = TOP - H_PEP
strip_bot = y + G_BLK + XLAB_H
fig.text(0.10 / FW, (strip_bot + strip_top) / 2 / FH, YLAB, fontsize=FS,
         rotation=90, va="center", ha="center", linespacing=1.15)

hand = [mpl.patches.Patch(facecolor=PU, label="> 2-fold protected"),
        mpl.patches.Patch(facecolor=CY, label="> 2-fold exposed"),
        mpl.patches.Patch(facecolor=NS, label="not significant")]
fig.legend(handles=hand, loc="lower left", bbox_to_anchor=(0.015, 0.004), ncol=1,
           fontsize=FS, frameon=False, handlelength=1.0, handleheight=0.85,
           labelspacing=0.28, borderpad=0)

fig.savefig("Fig_PSM_receptors_2in.png", dpi=600, facecolor="white")
fig.savefig("Fig_PSM_receptors_2in.svg", format="svg", facecolor="white")
print("panel", FW, "x", round(FH, 3), "in | bottom", round(y, 3))
