"""启动 Phase 05D 的有限数据检查，保留公共表达与功能序列回执。"""

import gzip
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen,Request

from Bio import SeqIO
from io import StringIO

from formal_compute import *

D = SDR/"phase05d"/"expression"
WEB = "https://wheatomics.sdau.edu.cn"
PROJECT = "PRJEB5314_paired_tbl"


def request(url,path):
    path.parent.mkdir(parents=True,exist_ok=True)
    if not path.exists():
        req = Request(url,headers={"User-Agent":"WheatFamily-Agent academic analysis"})
        with urlopen(req,timeout=25) as resp:
            body = resp.read()
        path.write_bytes(body)
    return path.read_text(encoding="utf8")


def phase_table(name,result):
    write_table(D/(name+".tsv"),result)


def expression():
    locus = {r["gene_id"]:r for r in rows(SENS/"cohort_membership.tsv") if r["species_id"]=="Ta" and r["in_S"]=="True"}
    # 分批获取同一 PUB 项目已经发布的基因汇总值。
    genes = sorted(locus)
    incoming, values, calls = [],[],[]
    for i in range(0,len(genes),20):
        selected = genes[i:i+20]
        url = WEB+"/api/expression/query?"+urlencode(dict(gene_ids=",".join(selected),project=PROJECT))
        path = D/"public_receipts"/f"expression_{i//20+1:02}.json"
        try:
            envelope = json.loads(request(url,path))
            answer = envelope["data"]
            assert envelope["success"] and answer["project"]==PROJECT
            indexed = {r["gene_id"]:r["points"] for r in answer["results"]}
            conversion = answer.get("genes_converted",{})
            calls.append(dict(url=url,receipt=rel(path),sha256=sha_file(path),status="retrieved",
                              database_timestamp=envelope.get("timestamp",NA)))
        except (OSError,ValueError,KeyError,AssertionError) as e:
            indexed,conversion = {},{}
            calls.append(dict(url=url,receipt=rel(path),status="unavailable",detail=str(e)))
        for g in selected:
            alias = conversion.get(g,g)
            points = indexed.get(alias,[])
            record = dict(gene_id=g,stable_locus_key=locus[g][KEY],family=locus[g]["SDR_family"],source_gene_id=alias,
                          retrieved_points=len(points),retrieval_status="mapped_profile" if points else "unavailable",source=rel(path),
                          same_chromosome_prefix=g.split("03G")[0]==alias.split("02G")[0])
            incoming.append(record)
            for p in points:
                values.append(record|dict(organ_stage=p["label"],mean_TPM=p["value"],provider_SD=p["std"],project=PROJECT))
    for accession in ("PRJEB5314","PRJNA780107"):
        url = "https://www.ebi.ac.uk/ena/portal/api/filereport?"+urlencode(dict(accession=accession,result="read_run",
            fields="run_accession,sample_accession,scientific_name,sample_title,library_layout,experiment_title,fastq_bytes",format="tsv"))
        path = D/"public_receipts"/(accession+"_runs.tsv")
        try:
            request(url,path)
            result = list(rows(path))
            assert result and all(r["run_accession"] for r in result)
            bytes_total = sum(int(b) for r in result for b in r["fastq_bytes"].split(";") if b.isdigit())
            calls.append(dict(url=url,receipt=rel(path),sha256=sha_file(path),status="retrieved",records=len(result),
                library_layouts=pack(r["library_layout"] for r in result),fastq_compressed_bytes=bytes_total))
        except (OSError,ValueError,KeyError,AssertionError) as e:
            calls.append(dict(url=url,receipt=rel(path),status="unavailable",detail=str(e)))
    # 焦点映射增加双向别名确认，保留服务端响应与本地坐标版本分离。
    for gene in FOCAL[:2]:
        record = next(r for r in incoming if r["gene_id"]==gene)
        alias = record["source_gene_id"]
        path = D/"public_receipts"/(alias+"_detail.json")
        url = WEB+"/api/genes/detail/"+alias
        try:
            envelope = json.loads(request(url,path))
            assert envelope["success"]
            idset = envelope["data"]["gene_ids"]
            record.update(confirmed_focal_alias=gene in idset and alias in idset,alias_receipt=rel(path))
            calls.append(dict(url=url,receipt=rel(path),sha256=sha_file(path),status="retrieved"))
        except (OSError,ValueError,KeyError,AssertionError) as e:
            calls.append(dict(url=url,receipt=rel(path),status="unavailable",detail=str(e)))
    aliases = Counter(r["source_gene_id"] for r in incoming if r["retrieved_points"])
    for r in incoming:
        r["unique_alias_in_Ta_S"] = bool(r["retrieved_points"] and aliases[r["source_gene_id"]]==1)
    phase_table("public_input_receipts",calls)
    phase_table("expression_id_mapping",incoming)
    phase_table("Ta_developmental_expression",values)
    return incoming,values,calls


def function_mapping():
    references = {"TaFAR2":"KJ675403","TaFAR3":"KT963076","TaFAR4":"KT963077"}
    results,need = [],{}
    for name,acc in references.items():
        url = "https://www.ebi.ac.uk/ena/browser/api/embl/"+acc
        path = D/"public_receipts"/(acc+".embl")
        try:
            rec = SeqIO.read(StringIO(request(url,path)),"embl")
            assert rec.id.split(".")[0]==acc
            translate = [(f.qualifiers["translation"][0],f.qualifiers.get("protein_id",[NA])[0])
                         for f in rec.features if f.type=="CDS" and "translation" in f.qualifiers]
            assert len(translate)==1,acc
            seq,accession = translate[0]
            need[name] = dict(functional_name=name,nucleotide_accession=rec.id,protein_accession=accession,
                protein_aa=len(seq),protein_sha256=sha_text(seq.encode()),source=url,receipt=rel(path),reference_protein=seq)
        except (OSError,ValueError,AssertionError) as e:
            results.append(dict(functional_name=name,nucleotide_accession=acc,match_state="reference_unavailable",error=str(e)))
    meta = next(r for r in rows(GENOMES) if r["species_id"]=="Ta" and r["file_type"]=="protein")
    source = ROOT/meta["local_path"]
    assert sha_file(source)==meta["local_sha256"]
    ids = {}
    if need:
        for header,seq in fasta_records(source):
            s = seq.decode().removesuffix("*")
            for n,record in need.items():
                if s==record["reference_protein"]:
                    ids.setdefault(n,set()).add(header[0])
    model = {r["protein_fasta_id"]:r for r in rows(SENS/"isoform_features.tsv") if r["species_id"]=="Ta"}
    for name,record in need.items():
        matches = ids.get(name,set())
        stable = {model[pid][KEY] for pid in matches if pid in model}
        record.pop("reference_protein")
        results.append(record | dict(exact_official_proteins=pack(matches),exact_frozen_core_loci=pack(stable),
            match_state="exact_frozen_model" if stable else "exact_official_outside_core" if matches else "no_exact_official_protein",
            official_proteome=meta["local_path"],official_proteome_sha256=meta["local_sha256"],
            functional_evidence="Wang et al. 2016, published construct; DOI 10.1038/srep25008"))
    phase_table("functional_reference_mapping",results)
    return results


def publish(mapped,values,calls,functions):
    focal = [r for r in mapped if r["gene_id"] in FOCAL[:2]]
    exact = sum(r["match_state"]=="exact_frozen_model" for r in functions)
    focus_values = [r for r in values if r["gene_id"] in FOCAL[:2]]
    phase_table("Ta_SDR117E_focal_developmental_expression",focus_values)
    peak = {g:max((r for r in focus_values if r["gene_id"]==g),key=lambda r:r["mean_TPM"],default=None) for g in FOCAL[:2]}
    statement = "\n".join(f"- {r['gene_id']} → {r['source_gene_id']}，{r['retrieved_points']} 个组织/时期，"
                            f"焦点别名双向记录 {r.get('confirmed_focal_alias',NA)}。" for r in focal)
    enas = "\n".join(f"- {r['receipt']}，{r['status']}，{r.get('records','NA')} 条运行；压缩数据 {r.get('fastq_compressed_bytes',0)/1e9:.1f} GB。"
                     for r in calls if "filereport" in r["url"])
    focus_peaks = "；".join(f"{g} 在 {r['organ_stage']} 的图谱均值最高（{r['mean_TPM']:.3f} TPM）"
                          for g,r in peak.items() if r)
    report = f"""# Phase 05D 数据可行性与启动

已启动 Ta 组织表达和功能参照的低成本入组。对 95 个 Ta 冻结严格座，从 WheatOmics 2.0 查询 Chinese Spring 的 PRJEB5314 paired atlas，{sum(r['retrieved_points']>0 for r in mapped)} 座取得表达记录，共 {len(values)} 个座–组织/时期汇总值。服务端返回基因级平均 TPM 与 SD。原研究为根、茎、叶、穗、籽粒各三个时期并有生物学重复，API 是汇总接口，不能用作重复级检验输入。服务端以 02G 检索，当前 03G 通过显式别名匹配，所有转换和碰撞见逐座表。用非相同品系或同源拷贝有歧义的记录继续单列。

{statement}

该图谱中，{focus_peaks}。组织阶段排序限于图谱均值，不推导显著性、转录本特异表达或 Ta/Td 差异。

PRJNA780107 有 0–10 DAP 的六个籽粒时期、各三个生物学重复，研究明确使用 IWGSC RefSeq v2.1，适合作独立籽粒发育对照。两个项目的运行索引请求与状态均保留。公开归档的原始读段适合需要时定向量化；当前优先使用可对账的公开 TPM，保持统计描述层级。

{enas}

2016 年小麦 TaFAR2/3/4 功能构建体按公共 EMBL CDS 翻译与本版全部 Ta 官方蛋白作精确对账。{sum(r["match_state"]!="reference_unavailable" for r in functions)} 个构建体完成对账，{exact} 个与冻结核心异构体有精确蛋白匹配。未精确匹配的构建体保持参考证据，功能归因限于实验对象。表达数据先作为 Ta 焦点组织/发育背景，Td 的表达需单独核实同品系与版本。

[WheatOmics 表达接口](https://wheatomics.sdau.edu.cn/api/docs) · [PRJEB5314](https://www.ebi.ac.uk/ena/browser/view/PRJEB5314) · [PRJNA780107 原研究](https://doi.org/10.3390/biology11020281) · [TaFAR 构建体研究](https://doi.org/10.1038/srep25008)
"""
    (D/"Phase05D_Entry_Report.md").write_text(report,encoding="utf8")
    (HERE/"Phase05D_Data_Feasibility.md").write_text(report+
         "\n[Phase 05D 表达 ID](../../phase05d/expression/expression_id_mapping.tsv) · [公开数据回执](../../phase05d/expression/public_input_receipts.tsv) · "
         "[Ta 焦点表达](../../phase05d/expression/Ta_SDR117E_focal_developmental_expression.tsv) · "
         "[功能参照对账](../../phase05d/expression/functional_reference_mapping.tsv)\n",encoding="utf8")
    files = [p for p in sorted(D.rglob("*")) if p.is_file() and p.name!="sha256_manifest.tsv"]
    phase_table("sha256_manifest",[dict(path=rel(p),sha256=sha_file(p),bytes=p.stat().st_size) for p in files])
    print(f"05D 读入 Ta 表达座 {sum(r['retrieved_points']>0 for r in mapped)}/{len(mapped)}，功能参照精确核心命中 {exact}。",flush=True)


if __name__=="__main__":
    p,q,receipts = expression()
    publish(p,q,receipts,function_mapping())
