"""
Fig 5H step 2 - align HSP-16.48 to SIP-1 (BLOSUM62 global) and transfer the HSP-16.48 PK peptides (>=2-fold, FDR<=0.05) onto SIP-1 residue numbering.
Paths of the form <INPUT_DIR>/... refer to the input files of this step (structure files downloaded
from the RCSB PDB and outputs of the preceding steps; see the README of this figure folder).
"""
import requests, json, re, copy, os
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.Align import PairwiseAligner, substitution_matrices
import warnings
warnings.filterwarnings("ignore")

# Sequences
sip1 = "MSSLCPYTGRPTGLFRDFEDMMPYWAQRHSMLNNFNNIVPQQLNEVENTAQKFCVKLDVAAFKPEELKVNLEGHVLTIEGHHEVKTEHGFSKRSFTRQFTLPKDVDLAHIHTVINKEGQMTIDAPKTGSNTTVRALPIHTSAGHAVTQKPSSTTTTGKH"
h48  = "MLMLRSPFSDSNVLDHFLDEITGSVQFPYWRNADHNSFNFSDNIGEIVNDESKFSVQLDVSHFKPEDLKIELDGRELKIEGIQEKKSEHGYSKRSFSKMILLPEDVDLTSVKSAISNEGKLQIEAPKKTNSSRSIPINFVAKH"

# Alignment: SIP-1 -> HSP-16.48
al = PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "global"
aln = al.align(sip1, h48)[0]; A_, B_ = aln[0], aln[1]
s2h = {}; i = j = 0
for a, b in zip(A_, B_):
    if a != '-': i += 1
    if b != '-': j += 1
    if a != '-' and b != '-': s2h[i] = j
h2s = {v: k for k, v in s2h.items()}

# Download 4YDZ assembly
os.makedirs("data", exist_ok=True)
if not os.path.exists("data/4ydz.cif"):
    r = requests.get("https://files.rcsb.org/download/4YDZ.cif", timeout=120)
    open("data/4ydz.cif", "wb").write(r.content)
if not os.path.exists("data/4ydz_asm1.cif"):
    r = requests.get("https://files.rcsb.org/download/4YDZ-assembly1.cif", timeout=180)
    open("data/4ydz_asm1.cif", "wb").write(r.content)

P = MMCIFParser(QUIET=True)
asm = P.get_structure("asm", "data/4ydz_asm1.cif")
asu = P.get_structure("asu", "data/4ydz.cif")

# Track bars from SVG
svg = open("<INPUT_DIR>/Fig_HSP16-48_myosinTS_HSP90format.svg").read()

k = (127.58 - 105.07) / 38
res_of = lambda x: 70 + (x - 105.07) / k

defs = {mm.group(1): mm.group(2) for mm in re.finditer(r'<path id="([^"]+)" d="([^"]+)"', svg)}
bars = []
for mm in re.finditer(r'<use xlink:href="#([^"]+)" x="([-\d.]+)" y="([-\d.]+)" style="fill: (#[0-9a-fA-F]{6})"', svg):
    pid, ux, uy, fc = mm.groups()
    if fc.lower() not in ("#7b3294", "#00aeef") or pid not in defs: continue
    nums = np.array(re.findall(r'-?\d+\.?\d*(?:e-?\d+)?', defs[pid]), float).reshape(-1, 2)
    x = nums[:, 0] + float(ux); y = nums[:, 1] + float(uy)
    bars.append((fc.lower(), x.min(), x.max(), y.min(), y.max()))

track_bars = {"15": [], "25": []}
for fc, x0, x1, y0, y1 in sorted(bars, key=lambda p: (p[3] > 58, p[1])):
    strip = "15" if y0 < 58 else "25"
    s = res_of(x0) - 1 + 0.5; e = res_of(x1) - 1 - 0.5
    track_bars[strip].append((int(round(s)), int(round(e)), "purple" if fc == "#7b3294" else "cyan"))

# Sites
sites = {
    "β4/β8 IXI pocket": [68, 70, 72, 73, 112, 113, 114, 115],
    "β6+7 dimer interface": [91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 101],
    "C-term IXI motif": [129, 130, 131, 132, 133, 134, 135, 136, 137, 138, 139, 140, 141, 142, 143],
}

# Functional-site residue lists (HSP-16.48 numbering)

# Resolved residues in 4YDZ chain A and B
resA = {r.id[1] for r in asu[0]['A'] if r.id[0] == ' '}
resB = {r.id[1] for r in asu[0]['B'] if r.id[0] == ' '}

# pep_map: HSP-16.48 (start,end) -> SIP-1 (start,end)
def span(s, e):
    m_ = [h2s[r] for r in range(s, e + 1) if r in h2s]
    return (min(m_), max(m_)) if m_ else None

pep_map = {}
for strip in ("15", "25"):
    for s, e, c in track_bars[strip]:
        if (s, e) == (133, 142): sp = (134, 143)
        else: sp = span(s, e)
        pep_map[(s, e)] = sp

# Build output table
rows = []
for (s, e), (a, b) in pep_map.items():
    c15 = next((c for ss, ee, c in track_bars["15"] if (ss, ee) == (s, e)), None)
    c25 = next((c for ss, ee, c in track_bars["25"] if (ss, ee) == (s, e)), None)
    lab = {"purple": "protected", "cyan": "exposed", None: "not significant"}
    rows.append(dict(
        hsp1648_peptide=f"{s}-{e}",
        hsp1648_seq=h48[s-1:e],
        sip1_span=f"{a}-{b}",
        sip1_seq=sip1[a-1:b],
        myo_ts_15C=lab[c15],
        myo_ts_25C=lab[c25],
        sip1_residues=b - a + 1,
        resolved_long_chain_18_152=sum(r in resA for r in range(a, b + 1)),
        resolved_short_chain_45_141=sum(r in resB for r in range(a, b + 1)),
        shown_on_structure="no (SIP-1 residues 1-17 unresolved)" if sum(r in resA for r in range(a, b + 1)) == 0 else "yes"
    ))

PT = pd.DataFrame(rows)
PT.to_csv("HSP16-48_peptides_transferred_to_SIP1_4YDZ.csv", index=False)
print(PT[["hsp1648_peptide", "sip1_span", "myo_ts_15C", "myo_ts_25C", "resolved_long_chain_18_152", "resolved_short_chain_45_141", "shown_on_structure"]].to_string(index=False))