"""
Fig 5H step 1 - extract the SIP-1 (PDB 4YDZ) crystal dimer A:B plus the two neighbouring docked C-terminal segments (res 129-152) from the biological assembly.
Paths of the form <INPUT_DIR>/... refer to the input files of this step (structure files downloaded
from the RCSB PDB and outputs of the preceding steps; see the README of this figure folder).
"""
import copy, os
import warnings
warnings.filterwarnings("ignore")

from Bio.PDB import MMCIFParser, PDBIO, Structure, Model

# Sequences
sip1 = "MSSLCPYTGRPTGLFRDFEDMMPYWAQRHSMLNNFNNIVPQQLNEVENTAQKFCVKLDVAAFKPEELKVNLEGHVLTIEGHHEVKTEHGFSKRSFTRQFTLPKDVDLAHIHTVINKEGQMTIDAPKTGSNTTVRALPIHTSAGHAVTQKPSSTTTTGKH"

# Load the 4YDZ biological assembly
p = MMCIFParser(QUIET=True)
asm = p.get_structure("asm", "<INPUT_DIR>/4YDZ.cif")

os.makedirs("struct_sip1", exist_ok=True)

# sub-assembly: crystal dimer A:B + the two neighbouring C-terminal segments docked in its pockets
st = Structure.Structure("sip1_sub")
mo_ = Model.Model(0)
st.add(mo_)
for new, old, keep in (("A", "A", None), ("B", "B", None), ("C", "C-4", (129, 152)), ("D", "D-7", (129, 152))):
    c = copy.deepcopy(asm[0][old])
    c.detach_parent()
    c.id = new
    for r in [r for r in c if r.id[0] != ' ' or (keep and not keep[0] <= r.id[1] <= keep[1])]:
        c.detach_child(r.id)
    mo_.add(c)

io = PDBIO()
io.set_structure(st)
io.save("SIP1_4YDZ_dimerAB_with_docked_Cterm_segments.pdb")

for c in mo_:
    rs = [r.id[1] for r in c]
    print("chain", c.id, f"{min(rs)}-{max(rs)}", len(rs), "residues")