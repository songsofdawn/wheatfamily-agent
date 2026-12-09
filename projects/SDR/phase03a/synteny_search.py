"""生成普通小麦基因座间的蛋白对比，供坐标与共线性复核。"""
import json
import re
import subprocess

from search import MAP, OUT, ROOT, RUN, fasta_records, sha256, table
from families.build_reference_catalog import write_fasta


SYN = RUN / "synteny"
SUBGENOMES = "ABD"
DIAMOND = RUN / "diamond/diamond.exe"
FIELDS = "qseqid sseqid pident qlen slen qstart qend sstart send evalue bitscore".split()


def subgenome(seqid):
    return seqid[-1] if re.fullmatch(r"[1-7][ABD]", seqid) else "unplaced"


def run():
    SYN.mkdir(parents=True, exist_ok=True)
    inputs = {r["role"]: r for r in table(OUT / "Ta_SDR_input_audit.tsv")}
    relation = {r["protein_fasta_id"]: r for r in table(MAP) if r["protein_fasta_id"] != "NA"}
    reps = {}
    for header, raw in fasta_records(ROOT / inputs["protein"]["path"]):
        r = relation[header[0]]
        gid = r["gene_id"]
        seq = raw.decode("ascii").rstrip("*").replace("*", "X")
        previous = reps.get(gid)
        if previous is None or (len(seq), header[0]) > (len(previous[0]), previous[1]):
            reps[gid] = (seq, header[0], r["seqid"])
    write_fasta(SYN / "genes.fa", ((gid, s) for gid, (s, _, _) in reps.items()))
    commands = []
    for subgroup in (*SUBGENOMES, "unplaced"):
        source = f"{subgroup}.fa"
        write_fasta(SYN / source, ((gid, s) for gid, (s, _, c) in reps.items() if subgenome(c) == subgroup))
        target = f"{subgroup}.tsv"
        commands.extend([
            [str(DIAMOND), "makedb", "--in", source, "--db", subgroup, "--threads", "6"],
            [str(DIAMOND), "blastp", "--query", "genes.fa", "--db", subgroup, "--out", target,
             "--threads", "6", "--fast", "--evalue", "1e-8", "--max-target-seqs", "12",
             "--max-hsps", "1", "--outfmt", "6", *FIELDS],
        ])
    (SYN / "commands.json").write_text(json.dumps(
        [[DIAMOND.relative_to(ROOT).as_posix(), *c[1:]] for c in commands], indent=2), encoding="utf-8")
    (SYN / "version.txt").write_bytes(subprocess.check_output([str(DIAMOND), "version"]))
    (SYN / "binary_sha256.txt").write_text(sha256(DIAMOND), encoding="ascii")
    for command in commands:
        name = f"{command[1]}_{command[command.index('--db') + 1]}"
        print(f"共线性蛋白搜索 {name}", flush=True)
        with (SYN / f"{name}.log").open("wb") as log:
            subprocess.run(command, cwd=SYN, stdout=log, stderr=subprocess.STDOUT, check=True)
    with (SYN / "representatives.tsv").open("w", encoding="utf-8") as handle:
        handle.write("gene_id\tprotein_id\tseqid\n")
        for gid, (_, pid, chrom) in reps.items():
            handle.write(f"{gid}\t{pid}\t{chrom}\n")


if __name__ == "__main__":
    run()
