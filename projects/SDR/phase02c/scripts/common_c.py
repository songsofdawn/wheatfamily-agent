"""Phase 02C 的路径、只读输入和产物接口。"""
import json
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[1]
ROOT = OUT.parents[2]
SDR = OUT.parent
B = SDR / "phase02b"
sys.path.insert(0, str(ROOT / "scripts"))

from common import read_tsv, write_tsv
from families.inputs import sha256


def save(name, fields, rows):
    write_tsv(OUT / name, fields.split() if isinstance(fields, str) else fields, rows)


def report(name, text):
    (OUT / "reports" / name).write_text(text.strip() + "\n", encoding="utf-8")


def load(path):
    return json.loads(path.read_bytes())


def flag(value):
    return value is True or value == "True"


def present(value):
    return value not in ("NA", "", None)
