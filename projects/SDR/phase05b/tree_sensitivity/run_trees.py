"""执行归档对照、单替换及分家族的冻结证据序列敏感性树。"""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import re
import shutil
import subprocess
import sys
from time import perf_counter

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "expansion"))
from shared import B2, C, FAMILIES, ROOT, dump, rel, rows, sha_file, sha_text, unique, write_table
from Bio import Phylo, SeqIO

ENV = ROOT / ".venv/phase02"
IQ = next((ENV / "iqtree2").rglob("iqtree2.exe"))
MAFFT = next((ENV / "mafft").rglob("mafft.bat"))
EXPANSION = OUT.parent / "expansion"
FOCAL = "L064"
OCCUPANCY = .80


def table(name, data):
    write_table(OUT / (name + ".tsv"), data)


def fasta(path):
    with path.open(encoding="utf8") as handle:
        return {k: str(v.seq).upper() for k, v in unique(SeqIO.parse(handle, "fasta"), lambda r: r.id).items()}


def write_fasta(path, data):
    path.write_text("".join(f">{tip}\n{seq}\n" for tip, seq in data.items()), encoding="ascii")


def ungap(data):
    return {tip: seq.replace("-", "") for tip, seq in data.items()}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def match_file(path, expected):
    require(sha_file(path) == expected, f"指纹冲突 {rel(path)}")


def prepare():
    signed = {r["path"]: r["sha256"] for r in rows(EXPANSION / "sha256_manifest.tsv")}
    signed.update({k: r["sha256"] for k, r in json.loads((C / "run_manifest.json").read_text(encoding="utf8"))["artifacts"].items()})
    signed.update({k: r["sha256"] for k, r in json.loads((B2 / "run_manifest.json").read_text(encoding="utf8"))["artifacts"].items()})
    proteins = B2 / "integration/sequences/Triticeae_SDR_evidence_proteins.fasta"
    strict = B2 / "datasets/strict_comparison_set.tsv"
    mapping = B2 / "integration/sequences/sequence_id_mapping.tsv"
    files = [strict, proteins, mapping, EXPANSION / "locus_features.tsv", EXPANSION / "tree_tip_reconciliation.tsv",
             EXPANSION / "isoform_features.tsv", EXPANSION / "sha256_manifest.tsv", C / "run_manifest.json",
             B2 / "run_manifest.json", B2 / "datasets/dataset_manifest.json", IQ, MAFFT,
             C / "analyze_trees.py", C / "run_phylogeny.py", OUT.parent.parent / "phase05a/Claim_Evidence_Matrix.tsv",
             OUT.parent.parent / "phase04e/SDR117E_Local_Synteny.tsv",
             OUT.parent.parent / "phase04e/SDR117E_Evolutionary_Report.md",
             OUT.parent.parent / "phase04d/03_duplication/focal_tree_supported_splits.tsv"]
    signed.update({r["path"]: r["sha256"] for r in json.loads(
        (B2 / "datasets/dataset_manifest.json").read_text(encoding="utf8"))["datasets"].values()})
    for family in FAMILIES:
        source = C / family / "strict"
        files.extend(source / n for n in ("members.tsv", "input.fasta", "alignment.fasta", "ml.treefile", "ml.iqtree",
                                          "iqtree_receipt.json", "mafft_command.json"))
    for path in files:
        if rel(path) in signed:
            match_file(path, signed[rel(path)])
    table("input_manifest", [dict(path=rel(p), bytes=p.stat().st_size, sha256=sha_file(p),
                                  expected_sha256=signed.get(rel(p), "NA")) for p in dict.fromkeys(files)])
    frozen = unique(rows(strict), lambda r: r["stable_locus_key"])
    history = unique(rows(EXPANSION / "tree_tip_reconciliation.tsv"), lambda r: r["stable_locus_key"])
    models = unique(rows(EXPANSION / "locus_features.tsv"), lambda r: r["stable_locus_key"])
    map_index = unique((r for r in rows(mapping) if r["collection"] == "evidence"
                        and r["stable_locus_key"] in frozen), lambda r: r["stable_locus_key"])
    e_proteins = fasta(proteins)
    manifests, tips = [], []
    for family in FAMILIES:
        source = C / family / "strict"
        original = fasta(source / "input.fasta")
        msa = fasta(source / "alignment.fasta")
        members = unique(rows(source / "members.tsv"), lambda r: r["tip_id"])
        names = {t.name for t in Phylo.read(source / "ml.treefile", "newick").get_terminals()}
        require(original == ungap(msa) and original.keys() == names == members.keys(), family)
        iq_command = json.loads((source / "iqtree_receipt.json").read_text(encoding="utf8"))
        mafft_command = json.loads((source / "mafft_command.json").read_text(encoding="utf8"))
        match_file(IQ, iq_command["executable_sha256"])
        match_file(source / "alignment.fasta", iq_command["alignment_sha256"])
        match_file(source / "alignment.fasta", mafft_command["alignment_sha256"])
        model = re.search(r"^Model of substitution: (\S+)", (source / "ml.iqtree").read_text(encoding="utf8"), re.M)[1]
        fixed = iq_command["command"][1:]
        position = fixed.index("-m")
        fixed[position + 1] = model
        position = fixed.index("-mset")
        del fixed[position:position + 2]
        evidence = original.copy()
        changed = []
        for tip, seq in original.items():
            m = members[tip]
            digest = sha_text(seq.encode("ascii"))
            require(m["sequence_sha256"] == digest and int(m["sequence_length"]) == len(seq), f"{family}/{tip}")
            key = m["stable_locus_key"]
            e_id, e_tx = m["original_id"], m["transcript_id"]
            if m["role"] == "member":
                f, h, locus, index = frozen[key], history[key], models[key], map_index[key]
                e_id, e_tx = f["evidence_protein_id"], f["evidence_transcript_id"]
                require((m["original_id"], tip, digest) == (h["tree_original_id"], h["tip_id"], h["actual_input_sha256"])
                        and h["official_sha_ok"] == "True" and h["official_id_ok"] == "True"
                        and family == f["SDR_family"], f"树成员对账 {key}")
                require((e_id, e_tx) == (locus["evidence_protein_id"], locus["evidence_transcript_id"]) ==
                        (index["protein_id"], index["transcript_id"]), f"证据 ID 冲突 {key}")
                new_seq = e_proteins[index["sequence_id"]]
                require(sha_text(new_seq.encode("ascii")) == locus["evidence_sequence_sha256"] == index["sha256"], key)
                evidence[tip] = new_seq
            new = evidence[tip]
            if seq != new:
                changed.append(tip)
            tips.append(dict(family=family, tip_id=tip, stable_locus_key=key, role=m["role"], species=m["species"],
                             gene_id=m["gene_id"], original_protein_id=m["original_id"], original_transcript_id=m["transcript_id"],
                             evidence_protein_id=e_id, evidence_transcript_id=e_tx, original_aa=len(seq), evidence_aa=len(new),
                             original_sha256=digest, evidence_sha256=sha_text(new.encode("ascii")), sequence_changed=seq != new,
                             reason=("历史树与冻结证据蛋白序列不同" if seq != new else "异名同序列"
                                     if e_id != m["original_id"] else "原序列保留"),
                             source_members=rel(source / "members.tsv"), source_evidence=rel(proteins)))
        require(len(changed) == dict(zip(FAMILIES, (22, 24, 10, 0)))[family], f"替换数冲突 {family}")
        variants = [] if not changed else [("control", original, "realign"), ("evidence", evidence, "realign")]
        if family == "SDR117E":
            require((len(original), len(original[FOCAL]), len(evidence[FOCAL])) == (145, 551, 478), "焦点长度")
            variants += [("A1", original, "archive_msa"), ("A3", original | {FOCAL: evidence[FOCAL]}, "realign"),
                         ("A4_control", original, "matched_mask"), ("A4_single", original | {FOCAL: evidence[FOCAL]}, "matched_mask")]
        manifests.append(dict(family=family, scenario="archive", design="A0" if family == "SDR117E" else "archive",
                              status="ARCHIVE", tips=len(original), replaced=0, model=model, path=rel(source)))
        for scenario, seqs, mode in variants:
            directory = OUT / "runs" / family / scenario
            directory.mkdir(parents=True, exist_ok=True)
            # 掩蔽场景的输入 FASTA 保留完整序列，掩蔽只作用于训练比对列。
            write_fasta(directory / "input.fasta", seqs)
            row = dict(family=family, scenario=scenario, design="A2" if family == "SDR117E" and scenario == "control" else scenario,
                       status="PENDING", tips=len(original), replaced=sum(seqs[k] != original[k] for k in seqs),
                       model=model, path=rel(directory), mode=mode)
            manifests.append(row)
            dump(directory / "plan.json", dict(scenario=row, mafft=mafft_command["command"], iqtree=[str(IQ), *fixed],
                                              input_sha256=sha_file(directory / "input.fasta")))
            if mode == "archive_msa":
                shutil.copyfile(source / "alignment.fasta", directory / "alignment.fasta")
    table("tree_input_reconciliation", tips)
    replacements = [r | dict(experiment="family_evidence") for r in tips if r["sequence_changed"]]
    replacements.extend(r | dict(experiment="A3_A4_single") for r in tips if r["family"] == "SDR117E" and r["tip_id"] == FOCAL)
    table("isoform_replacements", replacements)
    table("tree_scenario_manifest", manifests)
    return manifests


def invoke(command, directory, log):
    with (directory / log).open("ab") as receipt:
        subprocess.run(command, cwd=directory, stdout=receipt, stderr=subprocess.STDOUT, check=True)


def align(row):
    directory = ROOT / row["path"]
    plan = json.loads((directory / "plan.json").read_text(encoding="utf8"))
    invoke([str(MAFFT), *plan["mafft"][1:]], directory, "mafft.log")
    require(ungap(fasta(directory / "alignment.fasta")) == fasta(directory / "input.fasta"), row["path"])


def column_signatures(msa, tips):
    counts = [0] * len(tips)
    for chars in zip(*(msa[t] for t in tips), strict=True):
        for i, aa in enumerate(chars):
            counts[i] += aa != "-"
        yield tuple(counts[i] if aa != "-" else 0 for i, aa in enumerate(chars))


def matched_mask(control, single):
    base = OUT / "runs/SDR117E"
    a, b = (fasta(ROOT / variant["path"] / "alignment.fasta") for variant in (control, single))
    tips = [t for t in a if t != FOCAL]
    sig_a = list(column_signatures(a, tips))
    sig_b = list(column_signatures(b, tips))
    index_b = {sig: i for i, sig in enumerate(sig_b) if any(sig)}
    pairs, coordinates, seen = [], [], set()
    for i, sig in enumerate(sig_a):
        j = index_b.get(sig)
        if j is not None:
            seen.add(j)
        occupancy = sum(x != 0 for x in sig) / len(tips)
        cause = ("no_identical_144_tip_residue_map" if j is None else "shared_tip_occupancy_below_0.80"
                 if occupancy < OCCUPANCY else "L064_gap_in_one_or_both" if "-" in (a[FOCAL][i], b[FOCAL][j])
                 else "retained")
        coordinates.append(dict(control_column=i + 1, single_column=j + 1 if j is not None else "NA",
                                shared_tip_occupancy=occupancy, reason=cause, masked_column=len(pairs) + 1 if cause == "retained" else "NA"))
        if cause == "retained":
            pairs.append((i, j))
    for j in sorted(set(range(len(sig_b))) - seen):
        coordinates.append(dict(control_column="NA", single_column=j + 1, reason="no_identical_144_tip_residue_map"))
    require(pairs and all(j < k for (_, j), (_, k) in zip(pairs, pairs[1:])), "掩蔽列不可单调对齐")
    table("alignment_mask_coordinates", coordinates)
    for n, (label, msa) in enumerate((("A4_control", a), ("A4_single", b))):
        write_fasta(base / label / "alignment.fasta", {tip: "".join(seq[p[n]] for p in pairs) for tip, seq in msa.items()})


def infer(row):
    start = perf_counter()
    directory = ROOT / row["path"]
    plan = json.loads((directory / "plan.json").read_text(encoding="utf8"))
    try:
        if row["mode"] == "realign" and not (directory / "alignment.fasta").exists():
            align(row)
        msa = fasta(directory / "alignment.fasta")
        seqs = fasta(directory / "input.fasta")
        require(msa.keys() == seqs.keys(), row["path"])
        if row["mode"] != "matched_mask":
            require(ungap(msa) == seqs, f"比对序列冲突 {row['path']}")
        fingerprint = dict(input_sha256=sha_file(directory / "input.fasta"), alignment_sha256=sha_file(directory / "alignment.fasta"),
                           iqtree=plan["iqtree"], executable_sha256=sha_file(IQ))
        token = directory / "execution.json"
        if token.exists():
            require(json.loads(token.read_text(encoding="utf8")) == fingerprint, f"重复运行指纹冲突 {row['path']}")
        else:
            require(not (directory / "ml.ckp.gz").exists(), f"无回执检查点 {row['path']}")
            dump(token, fingerprint)
        if not all((directory / n).exists() for n in ("ml.treefile", "ml.iqtree", "completed.json")):
            invoke(plan["iqtree"], directory, "iqtree_console.log")
            dump(directory / "completed.json", {"exit_code": 0})
        names = [t.name for t in Phylo.read(directory / "ml.treefile", "newick").get_terminals()]
        require(len(names) == len(msa) and set(names) == msa.keys(), row["path"])
        row.update(status="COMPLETE", alignment_sha256=fingerprint["alignment_sha256"], tree_sha256=sha_file(directory / "ml.treefile"))
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        row.update(status="BLOCKED", detail=str(exc))
    row["wall_seconds"] = round(perf_counter() - start, 3)
    print(row["family"], row["scenario"], row["status"], row["wall_seconds"], row.get("detail", ""), flush=True)


def main():
    manifests = prepare()
    lookup = {(r["family"], r["scenario"]): r for r in manifests}
    control, single = (lookup["SDR117E", s] for s in ("control", "A3"))
    args = [r for r in manifests if r["status"] == "PENDING" and r["mode"] != "matched_mask"]
    mafft_version = subprocess.run([str(MAFFT), "--version"], capture_output=True, check=True)
    versions = (mafft_version.stdout + mafft_version.stderr).decode(errors="replace")
    dump(OUT / "tool_versions.json", dict(mafft=re.search(r"v7\.\d+[^\r\n]*", versions)[0],
         iqtree=subprocess.check_output([str(IQ), "--version"], text=True).splitlines()[0], iqtree_sha256=sha_file(IQ)))
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = [pool.submit(infer, r) for r in sorted(args, key=lambda r: (r["family"] != "SDR117E", r["scenario"] == "evidence"))]
        try:
            for row in (control, single):
                # 由建树任务产生完整比对后再启动掩蔽分支。
                jobs[sorted(args, key=lambda r: (r["family"] != "SDR117E", r["scenario"] == "evidence")).index(row)].result()
            matched_mask(control, single)
            jobs.extend(pool.submit(infer, r) for r in manifests if r.get("mode") == "matched_mask")
        except (OSError, ValueError) as exc:
            for row in manifests:
                if row.get("mode") == "matched_mask":
                    row.update(status="BLOCKED", detail=str(exc))
        for job in jobs:
            job.result()
            table("tree_scenario_manifest", manifests)


if __name__ == "__main__":
    main()
