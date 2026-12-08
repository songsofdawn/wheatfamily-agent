"""用 BLAST+ 搜索完整蛋白组并保留逐 HSP 输出。"""

import csv
import os
from pathlib import Path
import shutil
import subprocess

from common import write_tsv
from .build_reference_catalog import write_fasta


RAW_COLUMNS = "qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore".split()
FIELDS = ["query_id", "protein_id", *RAW_COLUMNS[2:], "query_coverage", "target_coverage", "passed"]


def executable(root, name):
    binary = shutil.which(name)
    if binary:
        return Path(binary)
    if os.name == "nt":
        base = root / ".venv/phase02"
        matches = list(base.glob(f"blast/*/bin/{name}.exe"))
        if name == "mafft":
            matches = list(base.glob("mafft/*/mafft.bat"))
        if len(matches) == 1:
            return matches[0]
    raise ValueError(f"找不到 {name}，请使用 Phase 02 独立环境")


def run_blast(root, sequences, queries, directory, rules):
    blastp = executable(root, "blastp")
    makeblastdb = executable(root, "makeblastdb")
    targets = directory / "proteome.fasta"
    query_file = directory / "blast_queries.fasta"
    write_fasta(targets, sequences.items())
    write_fasta(query_file, queries.items())
    command = [str(makeblastdb), "-in", targets.name, "-dbtype", "prot", "-out", "protein_db"]
    search = [str(blastp), "-task", "blastp", "-query", query_file.name, "-db", "protein_db",
              "-evalue", str(rules["blast_reporting_evalue"]), "-num_threads", str(rules["threads"]),
              "-max_target_seqs", str(len(sequences)), "-outfmt", "6 " + " ".join(RAW_COLUMNS),
              "-out", "blast.raw.tsv"]
    if queries:
        for args, name in ((command, "makeblastdb"), (search, "blastp")):
            with (directory / f"{name}.log").open("wb") as handle:
                subprocess.run(args, cwd=directory, stdout=handle, stderr=subprocess.STDOUT, check=True)
    else:
        raise ValueError("跨物种 BLASTP 查询为空")
    rows = []
    with (directory / "blast.raw.tsv").open(encoding="utf-8", newline="") as handle:
        for raw in csv.reader(handle, delimiter="\t"):
            qid, pid, ident, length, qlen, slen, qstart, qend, start, end, evalue, score = raw
            rows.append(dict(query_id=qid, protein_id=pid, pident=float(ident), length=int(length),
                             qlen=int(qlen), slen=int(slen), qstart=int(qstart), qend=int(qend),
                             sstart=int(start), send=int(end), evalue=float(evalue), bitscore=float(score),
                             query_coverage=(int(qend) - int(qstart) + 1) / int(qlen),
                             target_coverage=(int(end) - int(start) + 1) / int(slen),
                             passed=int(length) >= rules["blast_min_length"] and
                             float(ident) > rules["blast_min_identity_exclusive"]))
    write_tsv(directory / "blast.tsv", FIELDS, rows)
    return rows, [[Path(args[0]).name, *args[1:]] for args in (command, search)]
