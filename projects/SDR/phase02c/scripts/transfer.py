"""对通过 Phase 01 验收的大麦做小规模迁移测试。"""
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
from hashlib import sha256 as digest
import re
import subprocess

from common_c import B, OUT, ROOT, load, read_tsv, report, save, sha256
from families.inputs import annotation, fasta, phase01_inputs, mapping_path
from families.run_blast_search import run_blast
from methods import PRIMARY, joined
from panel import prior_sequences, related
from phase02b_models import choose_seeds
from screen import CFG, RULES, reference, screen


def download_control(row, directory):
    acc = row["accession"]
    uniprot = row["database"] == "UniProt"
    url = (f"https://rest.uniprot.org/uniprotkb/{acc}.json" if uniprot else
           f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id={acc}&rettype=fasta&retmode=text")
    path = directory / (acc + (".json" if uniprot else ".fasta"))
    receipt = path.with_suffix(".retrieved")
    if not path.exists():
        temp = path.with_suffix(".part")
        subprocess.run(["curl.exe","--fail","--silent","--show-error","--location","--retry","2","--max-time","30",
                        "--output",str(temp),url],check=True)
        temp.replace(path)
        receipt.write_text(datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),encoding="ascii")
    if uniprot:
        item = load(path)
        seq = item["sequence"]["value"]
        version = item["entryAudit"]["sequenceVersion"]
        valid = item["primaryAccession"] == acc and item["organism"]["scientificName"] == "Hordeum vulgare"
    else:
        (identifier,seq), = fasta(path)
        valid = identifier == acc and "[Hordeum vulgare]" in path.read_text(encoding="utf-8").splitlines()[0]
        version = acc.split(".")[-1]
    if not valid or not seq:
        raise ValueError(f"大麦对照来源不符 {acc}")
    return seq, row | dict(url=url,version=version,sequence_sha256=digest(seq.encode()).hexdigest(),
                           path=path.relative_to(OUT).as_posix(),bytes=path.stat().st_size,local_sha256=sha256(path),
                           retrieved_at=receipt.read_text(encoding="ascii"),verification="local_SHA256")


def main():
    sid = CFG["transfer"]["species"]
    entries,_ = phase01_inputs(ROOT)
    meta, ref = reference()
    names = {
        "Hv":("Hv","Hordeum"), "Sc":("Sc","Secale"), "Ta":("Ta","Triticum aestivum"),
        "Td":("Td","Triticum turgidum"), "Tdic":("Tdic","Triticum dicoccoides"),
        "Tu":("Tu","Triticum urartu"), "Aet":("Aet","Aegilops")}
    candidates = []
    for candidate, prefixes in names.items():
        entry = entries[candidate]
        plant = [r for r in meta if r["species"] == prefixes[0] or r["species"].startswith(prefixes[1])]
        sources = [r for r in read_tsv(B / "config/sources.tsv") if
                   any(re.search(rf"\b{re.escape(x)}\b"," ".join(r.values()),re.I) for x in prefixes)]
        candidates.append(dict(species=candidate,assembly=entry["assembly_name"],phase01_status=entry["status"],
                               phase01_cross_file=entry["qc"]["status"],reference_species_rows=len(plant),
                               training_rows=sum(r["partition"]=="training" for r in plant),
                               calibration_rows=sum(r["partition"]=="calibration" for r in plant),
                               explicit_source_rows=len(sources),selected=candidate==sid,
                               rationale="采用 Morex V3 且有独立酶学锚点" if candidate==sid else
                               "列入可选；本期只运行一个物种"))
    save("benchmark/external_grass_species.tsv",list(candidates[0]),candidates)
    directory = OUT / "runs/grass_sources"
    directory.mkdir(exist_ok=True)
    anchors, manifests, failures = {},[],[]
    for row in read_tsv(OUT / "config/grass_controls.tsv"):
        try:
            seq,manifest = download_control(row,directory)
            anchors[row["accession"]] = seq
            manifests.append(manifest)
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            failures.append(dict(accession=row["accession"],reason=str(error)))
    save("runs/grass_download_manifest.tsv",list(manifests[0]),manifests)
    save("runs/grass_source_exclusions.tsv","accession reason",failures)
    seq = dict(fasta(ROOT / entries[sid]["files"]["protein"]))
    relations = annotation(mapping_path(ROOT,sid))
    by_gene = defaultdict(set)
    for pid, anns in relations.items():
        for ann in anns:
            by_gene[ann["gene_id"]].add(pid)
    family = defaultdict(list)
    for r in meta:
        if (r["reference_id"] in ref and r["partition"] == "training" and r["label"] != "negative"
                and r["family"] not in {"NA","Unclassified"} and r["species"] not in {"At","Os","Oryza","Arabidopsis"}):
            family[r["family"]].append(r)
    reps = {r["reference_id"]:ref[r["reference_id"]] for rows in family.values()
            for r in choose_seeds(rows,CFG["transfer"]["representative_seed_limit_per_family"])}
    discovery = OUT / "runs/grass_discovery"
    discovery.mkdir(exist_ok=True)
    hits,_ = run_blast(ROOT,seq,reps|anchors,discovery,RULES)
    nominated = defaultdict(set)
    observed_control = []
    for r in sorted(hits,key=lambda h:(h["query_id"],-h["bitscore"],h["protein_id"])):
        q,p = r["query_id"],r["protein_id"]
        min_id = 95 if q in anchors else 40
        min_cov = .90 if q in anchors else .65
        if q in nominated and q not in anchors:
            continue
        if r["pident"] < min_id or min(r["query_coverage"],r["target_coverage"]) < min_cov or p not in relations:
            continue
        nominated[q].update(a["gene_id"] for a in relations[p])
        if q in anchors:
            observed_control.append(r)
    background = sorted(set(by_gene)-set().union(*nominated.values()),
                        key=lambda g:digest(("phase02c-grass:"+g).encode()).digest())[:CFG["transfer"]["background_loci"]]
    included = set(background) | set().union(*nominated.values())
    target = {p:seq[p] for gid in sorted(included) for p in sorted(by_gene[gid])}
    output = screen("grass_screen",target,{p:relations[p] for p in target})
    prior,_ = prior_sequences()
    dedup = {}
    for k,s in prior.items():
        dedup.setdefault(s,k)
    homology_dir = OUT / "runs/grass_leakage"
    homology_dir.mkdir(exist_ok=True)
    similarity,_ = run_blast(ROOT,{k:s for s,k in dedup.items()},target,homology_dir,RULES)
    near = defaultdict(set)
    for h in similarity:
        if related(h):
            near[h["query_id"]].add(h["protein_id"])
    verified = {m["accession"]:m for m in manifests}
    links = defaultdict(list)
    for q, genes in nominated.items():
        for gid in genes:
            links[gid].append(q)
    rows, isoforms = [], []
    for gid in sorted(included):
        members = [output[p] for p in sorted(by_gene[gid])]
        qs = links[gid]
        linked = [verified[q] for q in qs if q in verified]
        complete_labels = {x["label"] for x in linked if len(nominated[x["accession"]]) == 1}
        truth = next(iter(complete_labels)) if len(complete_labels)==1 else "NA"
        if len(complete_labels)>1:
            truth = "conflict"
        methods = {m:any(x[k] for x in members) for m,k in PRIMARY.items()}
        top_families = joined(x["phylogeny_family"] if x["phylogeny_status"]=="supported" else x["family"]
                              for x in members if x["improved_phylogeny"])
        anticipated = joined(x["family"] for x in linked if x["label"]=="positive")
        if truth == "positive" and not methods["method_D"]:
            discrepancy = "known_positive_missed"
        elif truth == "negative" and methods["method_D"]:
            discrepancy = "known_negative_admitted"
        elif truth == "positive" and anticipated != "NA" and anticipated != top_families:
            discrepancy = "known_family_unassigned_or_discordant"
        elif truth == "NA" and methods["method_A"] and not methods["method_D"]:
            discrepancy = "broad_or_conflicting_evidence_requires_review"
        elif linked and truth == "NA":
            discrepancy = "multiple_locus_mapping"
        else:
            discrepancy = "NA"
        rows.append(dict(species=sid,gene_id=gid,protein_ids=joined(by_gene[gid]),selection="hash_background" if gid in
                         background else "anchor_or_reference_BLASTP", query_ids=joined(qs),known_anchors=joined(r["accession"] for r in linked),
                         anchor_publications=joined(r["publication"] for r in linked),expected_label=truth,
                         expected_family=anticipated, **methods, called_family=top_families,
                         accepted_statuses=joined(x["status"] for x in members),
                         evidence=joined(x["reasons"] for x in members),
                         near_prior_reference_count=len(set().union(*(near[p] for p in by_gene[gid]))),
                         interpretation=discrepancy,scope="external_transfer"))
        isoforms.extend(x | dict(gene_id=gid,species=sid) for x in members)
    save("benchmark/external_grass_validation.tsv",list(rows[0]),rows)
    save("benchmark/external_grass_isoforms.tsv",list(dict.fromkeys(k for r in isoforms for k in r)),isoforms)
    anchor_audit = [r | dict(mapped_genes=joined(nominated.get(r["accession"],set()))) for r in manifests]
    save("benchmark/external_grass_anchors.tsv",list(anchor_audit[0]),anchor_audit)
    save("runs/grass_anchor_hsps.tsv",list(observed_control[0]),observed_control)
    summary = Counter(r["interpretation"] for r in rows if r["interpretation"]!="NA")
    family_cases = "\n".join(f"- {r['gene_id']} · 对照 {r['known_anchors']} · 历史家族 {r['expected_family']} · 判为 {r['called_family']} · {r['evidence']}"
                             for r in rows if r["known_anchors"]!="NA")
    unmapped = [q for q in anchors if not nominated.get(q)]
    used = [r["reference_id"] for r in meta if r["species"] == sid and r["partition"] in {"training","calibration"}]
    seeds = {r["sequence_id"] for r in read_tsv(B / "runs/models/training_seeds.tsv")}
    report("External_Grass_Transfer.md",f"""
# 大麦小规模迁移测试

在 Phase 01 已验收的 Morex V3、Release 63 上试跑。依据为二倍体参考和可追溯的 Ant18、HvUXS1、HvUXE 和 ADH1 实验序列。Phase 02/02B 正式开发物种是 At/Os，模型参考元数据及来源配置的物种检索记录在候选表。未声明能完全排除 Pfam 的大麦参考或历史间接使用。

Phase 02B 大麦训练或校准分区记录为 {', '.join(used) or '无'}，其中实际家族 HMM 种子为 {', '.join(r for r in used if r in seeds) or '无'}。Ant18 序列 P51106 已收录，接近的对照仅用于迁移核对。

候选每个训练家族最多三个序列簇代表，以 BLASTP 各自最佳合格记录提名位点，随后加入预按基因 ID 的固定哈希抽取的 {len(background)} 个背景座及实验对照的映射座。可靠对照需要 ≥95% 一致性、双向 ≥90% 覆盖且唯一基因座。{len(rows)} 个测试座的 {len(target)} 条蛋白参加相同证据筛选，D 接纳 {sum(r['method_D'] for r in rows)} 座。其中 {sum(r['near_prior_reference_count']>0 for r in rows)} 座与旧参考达到同源隔离条件。测试属于外部迁移，候选富集和序列近邻限制了对完整蛋白组表现的推断。

实验锚点逐座结果

{family_cases}

未达到序列门槛的锚点为 {', '.join(unmapped) or '无'}。多座映射依据逐条 HSP 保留，候选中的相关蛋白不能代替唯一位点对照。差异分布为 {dict(summary)}。背景座没有人为赋予阴性标签。

[候选物种](../benchmark/external_grass_species.tsv) · [基因座结果](../benchmark/external_grass_validation.tsv) · [异构体](../benchmark/external_grass_isoforms.tsv) · [锚点与下载](../benchmark/external_grass_anchors.tsv)
""")


if __name__ == "__main__":
    main()
