"""
Fig 5H step 3 - build structmap_sip1.json: per-residue colour (purple protected / blue exposed) at 15 C and 25 C and the functional-site residue lists in SIP-1 numbering.
Paths of the form <INPUT_DIR>/... refer to the input files of this step (structure files downloaded
from the RCSB PDB and outputs of the preceding steps; see the README of this figure folder).
"""
import requests, json, os, re, copy, numpy as np
import warnings; warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser, PDBIO, Structure, Model
from Bio.Align import PairwiseAligner, substitution_matrices

# Sequences
sip1 = "MSSLCPYTGRPTGLFRDFEDMMPYWAQRHSMLNNFNNIVPQQLNEVENTAQKFCVKLDVAAFKPEELKVNLEGHVLTIEGHHEVKTEHGFSKRSFTRQFTLPKDVDLAHIHTVINKEGQMTIDAPKTGSNTTVRALPIHTSAGHAVTQKPSSTTTTGKH"
h48  = "MLMLRSPFSDSNVLDHFLDEITGSVQFPYWRNADHNSFNFSDNIGEIVNDESKFSVQLDVSHFKPEDLKIELDGRELKIEGIQEKKSEHGYSKRSFSKMILLPEDVDLTSVKSAISNEGKLQIEAPKKTNSSRSIPINFVAKH"

# Load 4YDZ ASU
p = MMCIFParser(QUIET=True)
asu = p.get_structure("asu", "<INPUT_DIR>/4YDZ.cif")[0]

# Load 4YDZ assembly
asm = MMCIFParser(QUIET=True).get_structure("asm", "<INPUT_DIR>/4YDZ-assembly1.cif")[0]

# Alignment SIP-1 -> HSP-16.48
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

# Functional sites (HSP-16.48 numbering)
sites = json.load(open("<INPUT_DIR>/hsp1648_structmap.json"))["sites"]

# Parse SVG to recover track bar coordinates
svg = open("<INPUT_DIR>/Fig_HSP16-48_myosinTS_HSP90format.svg").read()

k_scale = (127.58 - 105.07) / 38
res_of = lambda x: 70 + (x - 105.07) / k_scale

# Use-based bars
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

# Map peptide spans from HSP-16.48 to SIP-1 numbering
def span(s, e):
    m_ = [h2s[r] for r in range(s, e + 1) if r in h2s]
    return (min(m_), max(m_)) if m_ else None

pep_map = {}
for strip in ("15", "25"):
    for s, e, c in track_bars[strip]:
        if (s, e) == (133, 142): sp = (134, 143)
        else: sp = span(s, e)
        pep_map[(s, e)] = sp

sipcol = {}
for strip in ("15", "25"):
    cm = {}
    for s, e, c in track_bars[strip]:
        a, b = pep_map[(s, e)]
        for r in range(a, b + 1):
            assert r not in cm
            cm[r] = c
    sipcol[strip] = cm

sip_site_sets = {
    "β4/β8 IXI pocket": [h2s[r] for r in sites["β4/β8 IXI pocket"]],
    "β6+7 dimer interface": [h2s[r] for r in sites["β6+7 dimer interface"]],
    "C-term IXI motif": list(range(132, 142))
}

os.makedirs("struct_sip1", exist_ok=True)
json.dump(
    {"colors": {"ts15": {str(k): v for k, v in sipcol["15"].items()},
                "ts25": {str(k): v for k, v in sipcol["25"].items()}},
     "sites": sip_site_sets},
    open("struct_sip1/structmap_sip1.json", "w"),
    ensure_ascii=False, indent=1
)