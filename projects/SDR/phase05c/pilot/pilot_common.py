"""先导项目路径、指纹和表格原语。"""

from pathlib import Path
import json
import sys
from subprocess import check_output

OUT = Path(__file__).resolve().parent
SDR = OUT.parents[1]
ROOT = SDR.parents[1]
PHASE_B = SDR/"phase05b"
SENS = PHASE_B/"sensitivity"
TREE = PHASE_B/"tree_sensitivity"
B2 = SDR/"phase03b2"
PRE = SDR/"phase04/04A"
POST = SDR/"phase04d/01_methods/replayed"
ANN = SDR/"phase04d/02_annotation"
EVIDENCE_04E = SDR/"phase04e"
GENOMES = ROOT/"database/metadata/genome_manifest.tsv"
PAIRS = "pairwise_evolutionary_evidence.tsv"
GROUPS = "orthology_group_members.tsv"
ABD = "ABD_homeolog_groups.tsv"
REL_A = {"collinear_orthology_candidate","homeolog_phase03a_supported","homeolog_collinear_candidate"}
REL_B = {"tandem_paralog_candidate","proximal_paralog_candidate","segmental_paralog_candidate"}
FAMILIES = ("SDR114C","SDR117E","SDR119C","SDR368C")
KEY = "stable_locus_key"
BASE = "841b60782436e04251279076e69dc25051db9d4f"
FOCAL = ("TraesCS4A03G0970700","TraesCS7A03G0214000","TRITD4Av1G234280","TRITD7Av1G026230")
FOCAL_PAIRS = {frozenset((FOCAL[i],FOCAL[j])):label for i,j,label in
               ((0,1,"Ta_4A_7A"),(2,3,"Td_4A_7A"),(0,2,"Ta_Td_4A"),(1,3,"Ta_Td_7A"))}
GRID_CODONS = (100,150,200)
GRID_COVERAGE = (.70,.80,.90)
GRID_LOW = (.005,.01,.02)
GRID_HIGH = (1,2,3)
MAFFT = next((ROOT/".venv/phase02/mafft").rglob("mafft.bat"))
TOOLS = OUT/"tools"
sys.path.insert(0,str(PHASE_B/"expansion"))
from shared import NA, dump, fasta_records, rel, rows, sha_file, sha_text, unique, write_table


def table(name,data):
    write_table(OUT/(name+".tsv"), data)


def get(name):
    return list(rows(OUT/(name+".tsv")))


def git(*args):
    return check_output(["git",*args],cwd=ROOT,encoding="utf8").strip()


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def pair_key(a,b):
    if a==b:
        raise ValueError(f"座对端点重复 {a}")
    return " <> ".join(sorted((a,b)))


def short(row):
    return f"{row['species_id']}|{row['gene_id']}"


def info_number(value, default=0.0):
    return float(value) if value not in (NA,"",None) else default


def intact(row):
    return row["codon_analysis_eligible"]=="True"


def pack(values):
    return ";".join(sorted(set(values))) or NA
