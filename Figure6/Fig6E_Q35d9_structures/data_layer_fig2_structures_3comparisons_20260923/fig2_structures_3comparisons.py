"""
fig2_structures_3comparisons.py
================================
Paint age-/polyQ-altered PK accessibility onto the four Fig 2 structures
(7QVP collided ribosome, 7KRJ HSP90, 7TTT TRiC, 6MSE 26S proteasome)
for THREE comparisons:

    wtd6_vs_wtd1    wild type day 6  vs wild type day 1   (comparedby _wt_d1, sample _wt_d6)
    q35d6_vs_wtd1   Q35 day 6        vs wild type day 1   (comparedby _wt_d1, sample _polyq_d6)
    q35d1_vs_wtd1   Q35 day 1        vs wild type day 1   (comparedby _wt_d1, sample _polyq_d1)
All three are referenced to wild-type day 1, exactly as in the 20260626 notebooks.

Logic follows the four 2026-06-26 structure notebooks
(…PK_HSP90_structure / …PK_TRiC_structure / …PK_proteasome_structure / …PK_ribosome_structure),
consolidated: one chain-mapping step + one worm->human alignment per complex, then one
.cxc per (complex, comparison). Thresholds are unchanged: adj p <= 0.05, |log2FC| >= 1 (2-fold).

Colour convention (unchanged, matches the Fig 2 legend):
    purple  = decreased PK accessibility (half-tryptic log2FC < 0, or fully-tryptic log2FC > 0)
    #00aeef = increased PK accessibility (half-tryptic log2FC > 0, or fully-tryptic log2FC < 0)
PK values are already TO(abundance)-corrected in the preamble (corrected_ratio_based_sig_protein).

Usage:  python fig2_structures_3comparisons.py
Output: ./output/<Complex>_map_<PDB>_<comparison>.cxc  (open in ChimeraX: File > Open, or `open path.cxc`)
        OUT_DIR/<Complex>_<PDB>_<comparison>_mapped_peptides.csv
        OUT_DIR/summary_counts.csv
"""
import io
import json
import os
import time
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from Bio import Align

# ----------------------------------------------------------------------------
# 0. Shared preamble -> df_final
# ----------------------------------------------------------------------------
HERE = Path(__file__).resolve().parent
exec(open(HERE / "sui_pk_preamble.py").read())          # defines df_final, peptide_sele_sig_fc, ...
print("df_final:", df_final.shape)

OUT_DIR = HERE / "output"
OUT_DIR.mkdir(exist_ok=True)

# ----------------------------------------------------------------------------
# 1. The three comparisons
# ----------------------------------------------------------------------------
COMPARISONS = {
    "wtd6_vs_wtd1":   dict(compared="_wt_d1",    sample="_wt_d6"),
    "q35d6_vs_wtd1":  dict(compared="_wt_d1",    sample="_polyq_d6"),
    "q35d1_vs_wtd1":  dict(compared="_wt_d1",    sample="_polyq_d1"),
}
for tag, c in COMPARISONS.items():
    for col in (f"corrected_avg_log2_fc_comparedby{c['compared']}_pk{c['sample']}",
                f"adj_p-val_comparedby{c['compared']}_pk{c['sample']}"):
        assert col in df_final.columns, f"{tag}: missing column {col}"

# ----------------------------------------------------------------------------
# 2. PDB chain mapping helpers (verbatim from the notebooks)
# ----------------------------------------------------------------------------
def get_pdb_data(pdb_id):
    url = "https://data.rcsb.org/graphql"
    query = """
    query structure ($id: String!) {
      entry(entry_id: $id) {
        polymer_entities {
          rcsb_polymer_entity { pdbx_description }
          polymer_entity_instances {
            rcsb_polymer_entity_instance_container_identifiers { auth_asym_id }
          }
        }
      }
    }
    """
    for attempt in range(6):
        try:
            response = requests.post(url, json={"query": query, "variables": {"id": pdb_id}}, timeout=60)
            response.raise_for_status()
            break
        except requests.exceptions.RequestException as e:
            print(f"    retry {attempt + 1} for RCSB {pdb_id} ({type(e).__name__})"); time.sleep(2 ** attempt)
    else:
        raise RuntimeError(f"RCSB request failed for {pdb_id}")
    data = response.json()["data"]["entry"]
    rows = []
    for entity in data["polymer_entities"] or []:
        name = entity.get("rcsb_polymer_entity", {}).get("pdbx_description", "Unknown")
        for inst in entity["polymer_entity_instances"]:
            rows.append({"Protein Name": name,
                         "Author Chain ID": inst["rcsb_polymer_entity_instance_container_identifiers"]["auth_asym_id"]})
    return pd.DataFrame(rows)


def clean_protein_name(raw_name, name_map=None):
    name = raw_name.strip()
    if name.endswith(" 1") or name.endswith(" 2"):
        name = name[:-2]
    return (name_map or {}).get(name, name)


def chain_map_by_name(pdb_id, csv_data, name_map=None):
    """Match PDB polymer descriptions to a worm/human gene table -> chain table."""
    mapping_df = pd.read_csv(io.StringIO(csv_data))
    df_pdb = get_pdb_data(pdb_id)
    df_pdb["Protein Name"] = df_pdb["Protein Name"].apply(lambda s: clean_protein_name(s, name_map))
    df_pdb["match_key"] = df_pdb["Protein Name"].str.strip().str.lower()
    mapping_df["match_key"] = mapping_df["protein name"].astype(str).str.strip().str.lower()
    merged = pd.merge(df_pdb, mapping_df, on="match_key", how="left")
    out = merged.rename(columns={"human": "Human Gene", "c_elegans": "C. elegans Gene"})
    unmatched = out[out["Human Gene"].isna()]["Protein Name"].unique()
    print(f"  {pdb_id}: {len(df_pdb)} chains fetched, {out['Human Gene'].notna().sum()} matched; "
          f"unmatched descriptions: {list(unmatched)}")
    return out[["Author Chain ID", "Protein Name", "Human Gene", "C. elegans Gene"]]


# ---- HSP90 (7KRJ) ----
HSP90_CSV = """protein name,c_elegans,human
Heat shock protein HSP 90-alpha,daf-21,HSP90AA1
Prostaglandin E synthase 3,daf-41,p23
"""

# ---- TRiC (7TTT) ----
TRIC_CSV = """protein name,c_elegans,human
T-complex protein 1 subunit alpha,cct-1,TCP1
T-complex protein 1 subunit beta,cct-2,CCT2
T-complex protein 1 subunit gamma,cct-3,CCT3
T-complex protein 1 subunit delta,cct-4,CCT4
T-complex protein 1 subunit epsilon,cct-5,CCT5
T-complex protein 1 subunit zeta,cct-6,CCT6A
T-complex protein 1 subunit eta,cct-7,CCT7
T-complex protein 1 subunit theta,cct-8,CCT8
"""

# ---- collided ribosome (7QVP) ----
RIBOSOME_CSV = """c_elegans,human,protein name
rps-10,RPS10,40S ribosomal protein S10
rps-11,RPS11,40S ribosomal protein S11
rps-12,RPS12,40S ribosomal protein S12
rps-13,RPS13,40S ribosomal protein S13
rps-14,RPS14,40S ribosomal protein S14
rps-15,RPS15,40S ribosomal protein S15
rps-22,RPS15A,40S ribosomal protein S15a
rps-16,RPS16,40S ribosomal protein S16
rps-17,RPS17,40S ribosomal protein S17
rps-18,RPS18,40S ribosomal protein S18
rps-19,RPS19,40S ribosomal protein S19
rps-2,RPS2,40S ribosomal protein S2
rps-20,RPS20,40S ribosomal protein S20
rps-21,RPS21,40S ribosomal protein S21
rps-23,RPS23,40S ribosomal protein S23
rps-24,RPS24,40S ribosomal protein S24
rps-25,RPS25,40S ribosomal protein S25
rps-26,RPS26,40S ribosomal protein S26
rps-27,RPS27,40S ribosomal protein S27
rps-28,RPS28,40S ribosomal protein S28
rps-29,RPS29,40S ribosomal protein S29
rps-3,RPS3,40S ribosomal protein S3
rps-30,FAU,40S ribosomal protein S30
rps-1,RPS3A,40S ribosomal protein S3a
rps-4,RPS4X,"40S ribosomal protein S4, X isoform"
rps-5,RPS5,40S ribosomal protein S5
rps-6,RPS6,40S ribosomal protein S6
rps-7,RPS7,40S ribosomal protein S7
rps-8,RPS8,40S ribosomal protein S8
rps-9,RPS9,40S ribosomal protein S9
rps-0,RPSA,40S ribosomal protein SA
rpl-10,RPL10L,60S ribosomal protein L10-like
rpl-1,RPL10A,60S ribosomal protein L10a
rpl-11.1,RPL11,60S ribosomal protein L11
rpl-11.2,RPL11,60S ribosomal protein L11
rpl-13,RPL13,60S ribosomal protein L13
rpl-16,RPL13A,60S ribosomal protein L13a
rpl-14,RPL14,60S ribosomal protein L14
rpl-15,RPL15,60S ribosomal protein L15
rpl-17,RPL17,60S ribosomal protein L17
rpl-18,RPL18,60S ribosomal protein L18
rpl-20,RPL18A,60S ribosomal protein L18a
rpl-19,RPL19,60S ribosomal protein L19
rpl-21,RPL21,60S ribosomal protein L21
rpl-22,RPL22,60S ribosomal protein L22
rpl-23,RPL23,60S ribosomal protein L23
rpl-25.1,RPL23A,60S ribosomal protein L23a
rpl-25.2,RPL23A,60S ribosomal protein L23a
rpl-24.1,RPL24,60S ribosomal protein L24
rpl-26,RPL26,60S ribosomal protein L26
rpl-27,RPL27,60S ribosomal protein L27
Y37E3.8,RPL27A,60S ribosomal protein L27a
rpl-28,RPL28,60S ribosomal protein L28
rpl-29,RPL29,60S ribosomal protein L29
rpl-3,RPL3,60S ribosomal protein L3
rpl-30,RPL30,60S ribosomal protein L30
rpl-31,RPL31,60S ribosomal protein L31
rpl-32,RPL32,60S ribosomal protein L32
rpl-34,RPL34,60S ribosomal protein L34
rpl-35,RPL35,60S ribosomal protein L35
rpl-33,RPL35A,60S ribosomal protein L35a
rpl-36,RPL36,60S ribosomal protein L36
rpl-41,RPL36A,60S ribosomal protein L36a
rpl-37,RPL37,60S ribosomal protein L37
W01D2.1,RPL37,60S ribosomal protein L37
rpl-43,RPL37A,60S ribosomal protein L37a
rpl-38,RPL38,60S ribosomal protein L38
rpl-39,RPL39,60S ribosomal protein L39
rpl-4,RPL4,60S ribosomal protein L4
rpl-41.1,RPL41,60S ribosomal protein L41
rpl-41.2,RPL41,60S ribosomal protein L41
rpl-5,RPL5,60S ribosomal protein L5
rpl-6,RPL6,60S ribosomal protein L6
rpl-7,RPL7,60S ribosomal protein L7
rpl-7A,RPL7A,60S ribosomal protein L7a
rpl-2,RPL8,60S ribosomal protein L8
rpl-9,RPL9,60S ribosomal protein L9
rack-1,RACK1,Receptor of activated protein C kinase
ubl-1,RPS27A,Ubiquitin-40S ribosomal protein S27a
ubq-2,UBA52,Ubiquitin-60S ribosomal protein L40
"""
RIBOSOME_NAME_MAP = {"Ribosomal protein L37": "60S ribosomal protein L37"}
# NOTE (2026-09-23): gene spellings rpl-7A and Y37E3.8 corrected to match the dataset
# (the 20260626 notebook had rpl-7a / Y37E3.8a, so RPL7A and RPL27A were never painted).

# ---- 26S proteasome (6MSE; auth chain IDs shared by the 6MSB-6MSK series) ----
PROTEASOME_ROWS = [
    # 19S regulatory particle
    ("rpn-2", "PSMD1", "U"), ("rpn-3", "PSMD3", "V"), ("rpn-5", "PSMD12", "W"), ("rpn-6.1", "PSMD11", "X"),
    ("rpn-7", "PSMD6", "Y"), ("rpn-8", "PSMD7", "Z"), ("rpn-9", "PSMD13", "a"), ("rpn-10", "PSMD4", "b"),
    ("rpn-11", "PSMD14", "c"), ("rpn-12", "PSMD8", "d"), ("dss-1", "SEM1", "e"), ("rpn-1", "PSMD2", "f"),
    ("rpt-1", "PSMC2", "A"), ("rpt-2", "PSMC1", "B"), ("rpt-6", "PSMC5", "C"), ("rpt-3", "PSMC4", "D"),
    ("rpt-4", "PSMC6", "E"), ("rpt-5", "PSMC3", "F"),
    # 20S core particle (two copies of each subunit)
    ("pas-1", "PSMA6", "g"), ("pas-1", "PSMA6", "G"), ("pas-2", "PSMA2", "h"), ("pas-2", "PSMA2", "H"),
    ("pas-3", "PSMA4", "i"), ("pas-3", "PSMA4", "I"), ("pas-4", "PSMA7", "j"), ("pas-4", "PSMA7", "J"),
    ("pas-5", "PSMA5", "k"), ("pas-5", "PSMA5", "K"), ("pas-6", "PSMA1", "l"), ("pas-6", "PSMA1", "L"),
    ("pas-7", "PSMA3", "m"), ("pas-7", "PSMA3", "M"),
    ("pbs-1", "PSMB6", "n"), ("pbs-1", "PSMB6", "N"), ("pbs-2", "PSMB7", "o"), ("pbs-2", "PSMB7", "O"),
    ("pbs-3", "PSMB3", "p"), ("pbs-3", "PSMB3", "P"), ("pbs-4", "PSMB2", "q"), ("pbs-4", "PSMB2", "Q"),
    ("pbs-5", "PSMB5", "r"), ("pbs-5", "PSMB5", "R"), ("pbs-6", "PSMB1", "s"), ("pbs-6", "PSMB1", "S"),
    ("pbs-7", "PSMB4", "t"), ("pbs-7", "PSMB4", "T"),
]
PROTEASOME_MAP = pd.DataFrame(PROTEASOME_ROWS, columns=["C. elegans Gene", "Human Gene", "Author Chain ID"])

# ----------------------------------------------------------------------------
# 3. Worm -> human residue mapping by pairwise alignment (verbatim from the notebooks)
# ----------------------------------------------------------------------------
aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5
aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")

CACHE_FILE = HERE / "uniprot_cache.json"           # persists sequences + gene->accession between runs
_cache = json.load(open(CACHE_FILE)) if CACHE_FILE.exists() else {"seq": {}, "gene": {}}
seq_cache, human_gene_map, alignment_cache = _cache["seq"], _cache["gene"], {}


def _save_cache():
    json.dump({"seq": seq_cache, "gene": human_gene_map}, open(CACHE_FILE, "w"))


def _get(url, **kw):
    """requests.get with retries (UniProt / proxy hiccups)."""
    for attempt in range(6):
        try:
            r = requests.get(url, timeout=60, **kw)
            r.raise_for_status()
            return r
        except (requests.exceptions.RequestException,) as e:
            wait = 2 ** attempt
            print(f"    retry {attempt + 1} for {url.split('?')[0]} in {wait}s ({type(e).__name__})")
            time.sleep(wait)
    raise RuntimeError(f"UniProt request failed repeatedly: {url}")


def get_uniprot_sequence(uniprot_id):
    if uniprot_id in seq_cache:
        return seq_cache[uniprot_id]
    r = _get(f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta")
    seq = "".join(l for l in r.text.splitlines() if not l.startswith(">"))
    seq_cache[uniprot_id] = seq
    _save_cache()
    return seq


def get_human_id_from_gene(gene_name):
    if gene_name in human_gene_map:
        return human_gene_map[gene_name]
    query = f"(gene_exact:{gene_name}) AND (organism_id:9606) AND (reviewed:true)"
    r = _get("https://rest.uniprot.org/uniprotkb/search",
             params={"query": query, "format": "json", "size": 1})
    res = r.json().get("results", [])
    hum_id = res[0]["primaryAccession"] if res else None
    human_gene_map[gene_name] = hum_id
    _save_cache()
    return hum_id


def map_coordinates_robust(ce_id, human_gene, ce_start, ce_end):
    clean_ce_id = ce_id.split("|")[1] if "|" in ce_id else ce_id
    clean_hu_id = get_human_id_from_gene(human_gene)
    if not clean_hu_id:
        return None, None, None
    seq_ce, seq_hu = get_uniprot_sequence(clean_ce_id), get_uniprot_sequence(clean_hu_id)
    if not seq_ce or not seq_hu:
        return None, None, None
    key = f"{clean_ce_id}_{clean_hu_id}"
    if key not in alignment_cache:
        alns = aligner.align(seq_ce, seq_hu)
        alignment_cache[key] = alns[0] if alns else None
    alignment = alignment_cache[key]
    if alignment is None:
        return None, None, None
    ce_ranges, hu_ranges = alignment.aligned
    wanted = set(range(int(ce_start) - 1, int(ce_end)))
    found = []
    for (cs, ce), (hs, he) in zip(ce_ranges, hu_ranges):
        for i in range(cs, ce):
            if i in wanted:
                found.append(hs + (i - cs))
    if not found:
        return None, None, None
    lo, hi = min(found), max(found)
    return lo + 1, hi + 1, seq_hu[lo:hi + 1]


def add_human_coordinates(df):
    starts, ends, seqs = [], [], []
    for _, row in df.iterrows():
        s, e, q = map_coordinates_robust(row["protein id"], row["Human Gene"], row["startposition"], row["endposition"])
        starts.append(s); ends.append(e); seqs.append(q)
    df = df.copy()
    df["Human Start"], df["Human End"], df["Human Peptide"] = starts, ends, seqs
    return df

# ----------------------------------------------------------------------------
# 4. ChimeraX header blocks per complex (verbatim from the notebooks)
# ----------------------------------------------------------------------------
HSP90_HEADER = [
    "close session", "open 7KRJ", "hide", "show cartoons", "surface #1", "hide pseudobonds",
    "lighting flat", "lighting soft", "set bgColor white",
    "# --- Tint each chain (surface) ---",
    "color #1/A #80B1D3 target s", "color #1/B #BEBADA target s",
    "color #1/C #8DD3C7 target s", "color #1/D #FDB462 target s",
    "# --- Base transparency ---", "transparency #1 85 target cs", "select clear",
    "# --- View ---",
    "view matrix camera 0.15249,-0.98687,0.05318,150.84,-0.88751,-0.16041,-0.43196,-15.02,0.43482,0.018672,-0.90032,-178.31",
]

TRIC_HEADER = [
    "close session", "open 7TTT", "hide", "show cartoons", "surface #1", "hide pseudobonds",
    "lighting flat", "lighting soft", "set bgColor white",
    "# --- Colour subunits (7TTT auth chains) ---",
    "color #1/G #808080", "# Alpha (CCT1)",
    "color #1/E #66BB6A", "# Beta (CCT2)",
    "color #1/H #DB7093", "# Gamma (CCT3)",
    "color #1/F #EEDD82", "# Delta (CCT4)",
    "color #1/D #E2725B", "# Epsilon (CCT5)",
    "color #1/I #FCCDE5", "# Zeta (CCT6)",
    "color #1/C #4682B4", "# Eta (CCT7)",
    "color #1/B #9370DB", "# Theta (CCT8)",
    "color #1/A black", "# Tubulin substrate",
    "# --- Base transparency ---", "transparency #1 85 target cs", "select clear",
    "# --- View ---",
    "view matrix camera 0.21084,-0.97645,0.045688,194.25,0.97314,0.20525,-0.10423,131.81,0.092401,0.066438,0.9935,545.17",
]

PROTEASOME_HEADER = [
    "close session", "open 6MSE", "hide", "show cartoons", "surface #1", "hide pseudobonds",
    "lighting flat", "lighting soft", "set bgColor white",
    "# --- Functional modules ---",
    "select /A-F", "color sel #e67e22 target cs", "name atpase_motor sel",
    "select /U-f", "color sel #7f8c8d target cs", "name lid_subunits sel",
    "select /g,G,h,H,i,I,j,J,k,K,l,L,m,M", "color sel #66BB6A target cs", "name alpha_ring sel",
    "select /n,N,o,O,p,P,q,Q,r,R,s,S,t,T", "color sel #f8c291 target cs", "name beta_ring sel",
    "# Substrate as red spheres",
    "select /u,v", "show sel atoms", "style sel sphere", "color sel red",
    "surface hide /u,v", "transparency /u,v 0 target a", "name substrate sel",
    "# --- Base transparency ---", "transparency #1 85 target cs", "select clear",
    "# --- View ---",
    "view matrix camera -0.21081,0.96803,-0.13597,101.93,0.82151,0.10006,-0.56134,-240.11,-0.52979,-0.23003,-0.81634,-443.47",
]

RIBOSOME_HEADER = [
    "close session", "open 7QVP", "hide ribbons", "show atoms",
    "lighting flat", "lighting soft", "set bgColor white",
    "# --- 60S white ---", "color #1 white", "transparency #1 30 target a",
    "# --- 40S light blue ---",
    "select #1/RA,RB,RC,RD,RE,RF,RG,RH,RI,RJ,RK,RL,RN,RO,RP,RQ,RR,RS,RT,RU,RV,RW,RX,RY,RZ,Ra,Rb,Rc,Rd,Re,Rf,Rg,Rh,"
    "SA,SB,SC,SD,SE,SF,SG,SH,SI,SJ,SK,SL,SN,SO,SP,SQ,SR,SS,ST,SU,SV,SW,SX,SY,SZ,Sa,Sb,Sc,Sd,Se,Sg",
    "color sel lightblue", "transparency sel 30 target a", "select clear",
    "# --- Collision interface pink ---",
    "select #1/LZ,RD,RA,RE,RU,RV,Rg,SH,SR,Sb,Sg", "color sel pink", "transparency sel 10 target a", "select clear",
    "# --- View ---",
    "view matrix camera -0.19401,0.030906,0.98051,1665.3,0.4934,0.86696,0.070307,431.14,-0.84789,0.49742,-0.18345,78.35",
]

COMPLEXES = {
    # name:      (pdb,   header,            paint-transparency command suffix,  chain-map builder)
    "HSP90":      ("7KRJ", HSP90_HEADER,      "0 target cs",  lambda: chain_map_by_name("7KRJ", HSP90_CSV)),
    "TRiC":       ("7TTT", TRIC_HEADER,       "0 target cs",  lambda: chain_map_by_name("7TTT", TRIC_CSV)),
    "proteasome": ("6MSE", PROTEASOME_HEADER, "0 target cs",  lambda: PROTEASOME_MAP.copy()),
    "ribosome":   ("7QVP", RIBOSOME_HEADER,   "10 target a",  lambda: chain_map_by_name("7QVP", RIBOSOME_CSV, RIBOSOME_NAME_MAP)),
}

# ----------------------------------------------------------------------------
# 5. Peptide -> colour and .cxc writer
# ----------------------------------------------------------------------------
BLUE, PURPLE = "#00aeef", "purple"


def classify(log_fc, p_type):
    """Return 'purple' (less accessible) / 'blue' (more accessible) / None."""
    p_type = str(p_type).lower()
    if "half" in p_type:
        return "purple" if log_fc < 0 else "blue" if log_fc > 0 else None
    if "full" in p_type:
        return "blue" if log_fc < 0 else "purple" if log_fc > 0 else None
    return None


def write_cxc(df_sig, log2fc_col, pdb_id, header, paint_transparency, out_path):
    regions = {"blue": defaultdict(list), "purple": defaultdict(list)}
    n = 0
    for _, row in df_sig.iterrows():
        if pd.isna(row["Human Start"]) or pd.isna(row["Human End"]) or pd.isna(row["Author Chain ID"]) or pd.isna(row[log2fc_col]):
            continue
        grp = classify(row[log2fc_col], row.get("peptidetype", ""))
        if grp:
            regions[grp][row["Author Chain ID"]].append(f"{int(row['Human Start'])}-{int(row['Human End'])}")
            n += 1

    cmds = [f"# {out_path.name}", f"# {pdb_id}: {log2fc_col}", f"# {n} peptide regions painted"] + header
    cmds.append("# --- PK accessibility changes ---")
    for grp, hexcol, name in (("blue", BLUE, "my_blue_regions"), ("purple", PURPLE, "my_red_regions")):
        if not regions[grp]:
            continue
        cmds.append(f"# {grp.upper()} = {'increased' if grp == 'blue' else 'decreased'} PK accessibility")
        for k, (chain, ranges) in enumerate(regions[grp].items()):
            cmds.append(f"{'select' if k == 0 else 'select add'} #1/{chain}:{','.join(ranges)}")
        cmds += [f"name {name} sel", f"color {name} {hexcol}",
                 f"transparency {name} {paint_transparency}", "select clear"]
    out_path.write_text("\n".join(cmds) + "\n")
    return n, {g: sum(len(v) for v in regions[g].values()) for g in regions}

# ----------------------------------------------------------------------------
# 6. Main loop
# ----------------------------------------------------------------------------
summary = []
for cname, (pdb_id, header, paint_tr, build_map) in COMPLEXES.items():
    print(f"\n=== {cname} ({pdb_id}) ===")
    chain_map = build_map()
    df_complex = df_final.merge(chain_map, left_on="genesymbol_clean", right_on="C. elegans Gene", how="inner")
    missing = sorted(set(chain_map["C. elegans Gene"].dropna()) - set(df_complex["genesymbol_clean"]))
    print(f"  {df_complex['genesymbol_clean'].nunique()} worm genes with PK peptides; "
          f"{len(df_complex)} peptide x chain rows; genes in map but not in data: {missing}")
    df_complex = add_human_coordinates(df_complex).reset_index()          # 'index' column = unique row key
    print(f"  human coordinates assigned for {df_complex['Human Start'].notna().sum()} rows")

    for tag, c in COMPARISONS.items():
        log2fc_col = f"corrected_avg_log2_fc_comparedby{c['compared']}_pk{c['sample']}"
        df_sig = peptide_sele_sig_fc(df_complex, pval_thres=0.05, fc_thres_protein=2, fc_thres_pk=2,
                                     fraction_type=["pk"], compared_cols=[c["compared"]],
                                     sample_types=[[c["sample"]]], groupby_index="index")
        stem = f"{cname}_map_{pdb_id}_{tag}"
        n, counts = write_cxc(df_sig, log2fc_col, pdb_id, header, paint_tr, OUT_DIR / f"{stem}.cxc")
        keep = ["genesymbol_clean", "Human Gene", "Author Chain ID", "peptidesequence", "peptidetype",
                "startposition", "endposition", "Human Start", "Human End", "Human Peptide",
                log2fc_col, f"adj_p-val_comparedby{c['compared']}_pk{c['sample']}"]
        df_out = df_sig[keep].copy()
        df_out["colour"] = [classify(v, t) for v, t in zip(df_out[log2fc_col], df_out["peptidetype"])]
        df_out.to_csv(OUT_DIR / f"{stem}_mapped_peptides.csv", index=False)
        summary.append(dict(complex=cname, pdb=pdb_id, comparison=tag, sig_peptide_rows=len(df_sig),
                            painted_regions=n, purple_less_accessible=counts["purple"],
                            blue_more_accessible=counts["blue"],
                            proteins=df_sig["genesymbol_clean"].nunique()))
        print(f"  {stem}.cxc  painted={n}  purple={counts['purple']}  blue={counts['blue']}")

pd.DataFrame(summary).to_csv(OUT_DIR / "summary_counts.csv", index=False)
print("\n", pd.DataFrame(summary).to_string(index=False))
print("\nOutputs in:", OUT_DIR)
