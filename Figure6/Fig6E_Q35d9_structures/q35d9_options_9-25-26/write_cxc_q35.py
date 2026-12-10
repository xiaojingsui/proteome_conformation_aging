"""ChimeraX .cxc scripts for the WT d9 / Q35 d9 structure options (same headers, camera and
paint conventions as fig2_structures_3comparisons.py).

  <Complex>_map_<PDB>_wtd9_vs_wtd1.cxc      standard map, WT d9 vs WT d1
  <Complex>_map_<PDB>_q35d9_vs_wtd1.cxc     standard map, Q35 d9 vs WT d1
  <Complex>_map_<PDB>_q35d9_vs_wtd9.cxc     standard map, direct contrast
  <Complex>_map_<PDB>_q35d9_novelty.cxc     shared with WT d9 = pale, new in Q35 d9 = saturated,
                                            WT-d9-only = beige; + 3D labels on the new segments
Needs: exp (struct_views dict), SNS["COMPLEXES"], anchors from struct_renders/<C>_anchors.json
"""
import json

CX_COL = {"purple": "purple", "blue": "#00aeef", "shared_purple": "#d9bcdd", "shared_blue": "#a8def3",
          "new_purple": "purple", "new_blue": "#00aeef", "lost": "#d8cba8"}
ORDER = {"lost": 0, "shared_blue": 1, "shared_purple": 2, "blue": 3, "new_blue": 3, "purple": 4, "new_purple": 4}
TAGN = {"wtd9": "wtd9_vs_wtd1", "q35d9": "q35d9_vs_wtd1", "direct": "q35d9_vs_wtd9", "novelty": "q35d9_novelty"}
DESC = {"wtd9": "WT day 9 vs WT day 1", "q35d9": "Q35 day 9 vs WT day 1", "direct": "Q35 day 9 vs WT day 9",
        "novelty": "Q35 day 9 vs WT day 1, coloured by whether the region is also changed in WT day 9"}


def write_all(exp, complexes, outdir, anchors=None, label_max=8):
    written = []
    for cname, (pdb, header, paint_tr, _) in complexes.items():
        E = exp[cname]
        for v in ("wtd9", "q35d9", "direct", "novelty"):
            items = sorted(E["views"][v], key=lambda x: ORDER[x["code"]])
            cmds = [f"# {cname}_map_{pdb}_{TAGN[v]}.cxc", f"# {DESC[v]}",
                    "# PK accessibility: purple = less accessible, #00aeef = more accessible (adj p <= 0.05, >= 2-fold)"]
            if v == "novelty":
                cmds += ["# pale purple/blue (#d9bcdd/#a8def3) = changed in both WT d9 and Q35 d9 (colour = Q35 direction)",
                         "# saturated purple/#00aeef = changed in Q35 d9 only (new); beige #d8cba8 = changed in WT d9 only"]
            cmds += list(header) + ["# --- PK accessibility changes ---"]
            by = {}
            for it in items:
                by.setdefault(it["code"], []).append(it)
            for code in sorted(by, key=lambda c: ORDER[c]):
                grp = by[code]
                nm = f"pk_{code}"
                for k, it in enumerate(grp):
                    cmds.append(f"{'select' if k == 0 else 'select add'} #1/{it['chain']}:{it['resi'].replace('+', ',')}")
                cmds += [f"name {nm} sel", f"color {nm} {CX_COL[code]}", f"transparency {nm} {paint_tr}", "select clear"]
            if v == "novelty" and anchors is not None:
                A = anchors.get(cname, {}).get("front", {})
                segs = E["segs"]
                # one label per (gene, range): the copy with most visible pixels in the front view
                best = {}
                for s in segs:
                    a = A.get(str(s["id"]), {"n_px": 0})
                    if a["n_px"] and (s["key"] not in best or a["n_px"] > best[s["key"]][1]):
                        best[s["key"]] = (s, a["n_px"])
                chosen = sorted(best.values(), key=lambda t: -t[1])[:label_max]
                if chosen:
                    cmds.append("# --- labels on Q35-new segments visible in this view (move/resize as needed) ---")
                for s, _ in chosen:
                    res = s["resi"].split("+")[0]
                    a_, b_ = (res.split("-") + [res])[:2]
                    mid = (int(a_) + int(b_)) // 2
                    txt = s["label"].replace("\n", ", ")
                    cmds.append(f'label #1/{s["chain"]}:{mid} residues text "{txt}" height 3 color black bgColor #ffffffcc')
            fn = f"{outdir}/{cname}_map_{pdb}_{TAGN[v]}.cxc"
            open(fn, "w").write("\n".join(cmds) + "\n")
            written.append(fn)
    return written
