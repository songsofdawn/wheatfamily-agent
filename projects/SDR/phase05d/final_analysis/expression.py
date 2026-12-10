"""核对历史图谱、独立反向别名并生成描述统计。"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
from statistics import mean, median, pstdev
from math import isclose, isfinite, log2

from phase_common import ARCH, ENTRY, ROOT, KEY, NA, OUT, PUBLIC, FAMILIES, FOCAL, FAR4
from Bio import SeqIO

from phase_common import fetch, json_read, pack, rel, rows, sha_file, sha_text, strict_loci, table, unique

STAGES = {organ:tuple(f"{organ}_Z{z}" for z in zs) for organ,zs in (
    ("root",(10,13,39)),("stem",(30,32,65)),("leaf",(10,23,71)),
    ("spike",(32,39,65)),("grain",(71,75,85)))}
ORDER = tuple(stage for stages in STAGES.values() for stage in stages)
PROJECT = "PRJEB5314_paired_tbl"
DETAIL = "https://wheatomics.sdau.edu.cn/api/genes/detail/"
IWGSC_CROSSWALK = "https://graingenes.org/GG3/sites/default/files/iwgsc_corres/allIWGSC_correspondances.csv"
LEGACY_PEP = ("https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/triticum_aestivum/pep/"
              "Triticum_aestivum.IWGSC.pep.all.fa.gz")


def audit_alias(locus, forward, cohort_alias_counts):
    key, gene, old = locus[KEY], locus["gene_id"], forward["source_gene_id"]
    url = DETAIL+old
    receipt = ENTRY/"public_receipts"/f"{old}_detail.json"
    detail, error = {}, NA
    if old != NA:
        try:
            if not receipt.exists():
                receipt = fetch(url,PUBLIC/"aliases"/f"{old}_detail.json",25)
            payload = json_read(receipt)
            detail = payload.get("data") or {} if payload.get("success") else {}
        except (OSError,ValueError) as exc:
            error = str(exc)
    ids = set(detail.get("gene_ids") or [])
    current = sorted(x for x in ids if "03G" in x)
    prior = sorted(x for x in ids if "02G" in x)
    chromosome = str(detail.get("chromosome",NA)).removeprefix("chr")
    chr_ok = chromosome.casefold()==locus["chromosome"].casefold()
    same_strand = detail.get("strand")==locus["strand"]
    unique_alias = cohort_alias_counts[old]==1
    reverse = detail.get("query_gene")==old and prior==[old] and current==[gene]
    state = ("eligible_reciprocal_alias" if reverse and chr_ok and same_strand and unique_alias
             else "copy_alias_ambiguous" if len(current)>1 or len(prior)>1 or not unique_alias
             else "id_unverified" if not detail or not reverse else "model_conflict")
    return {KEY:key,"gene_id":gene,"family":locus["SDR_family"],"subgenome":locus["subgenome"],
        "source_gene_id":old,"forward_receipt":forward["source"],"reverse_url":url,
        "reverse_receipt":rel(receipt) if receipt.exists() else NA,"reverse_sha256":sha_file(receipt) if receipt.exists() else NA,
        "cohort_02g_count":cohort_alias_counts[old],"unique_in_95":unique_alias,"reverse_verified":reverse,
        "provider_aliases":";".join(sorted(ids)) or NA,"provider_model_reference":detail.get("genome",NA),
        "provider_chromosome":chromosome,"provider_start":detail.get("start",NA),"provider_end":detail.get("end",NA),
        "provider_strand":detail.get("strand",NA),"provider_protein_length":detail.get("protein_length",NA),
        "official_chromosome":locus["chromosome"],"official_start":locus["locus_start"],"official_end":locus["locus_end"],
        "official_strand":locus["strand"],"evidence_protein_aa":locus["evidence_protein_aa"],
        "chr_consistent":chr_ok,"strand_consistent":same_strand,"mapping_state":state,
        "analysis_eligible":state=="eligible_reciprocal_alias",
        "model_evidence":"provider_reciprocal_locus_alias_with_chr_and_strand;isoform_equivalence_unassessed",
        "mapping_scope":"strict_atlas_cohort_only","error":error}


def reconcile_official(audits,loci):
    official = fetch(IWGSC_CROSSWALK,PUBLIC/"allIWGSC_correspondances.csv",240)
    assert official.stat().st_size==26406050,"GrainGenes 2024 年版本的下载字节数与本轮回执不符"
    groups = unique(loci,lambda r:r["gene_id"])
    from_current,to_current = defaultdict(set),defaultdict(set)
    with official.open(encoding="utf-8-sig") as f:
        assert next(f).split()==["v1.0","v1.1","v2.1","css2014"]
        for line in f:
            fields = line.split()
            assert len(fields)==4,fields
            _,old,g,_ = fields
            if old!="-" and g!="-":
                from_current[g].add(old)
                to_current[old].add(g)
    legacy = fetch(LEGACY_PEP,PUBLIC/"Triticum_aestivum.IWGSC.pep.all.fa.gz",140)
    wanted = {r["source_gene_id"] for r in audits}
    protein = defaultdict(list)
    with gzip.open(legacy,"rt",encoding="utf8") as f:
        for r in SeqIO.parse(f,"fasta"):
            old = r.id.split(".")[0]
            if old in wanted:
                protein[old].append((r.id,r.description.split()[2],sha_text(str(r.seq).rstrip("*").encode("ascii"))))
    source_hashes = sha_file(official),sha_file(legacy)
    for r in audits:
        g,old = r["gene_id"],r["source_gene_id"]
        known_old,known_current = from_current[g],to_current[old]
        official_pair = known_old=={old} and known_current=={g}
        old_proteins = protein[old]
        exact_e = [pid for pid,_,digest in old_proteins if digest==groups[g]["evidence_sequence_sha256"]]
        pre = r["mapping_state"]
        r.update(official_crosswalk_file=rel(official),official_crosswalk_url=IWGSC_CROSSWALK,
                 official_crosswalk_sha256=source_hashes[0],official_03g_to_02g=pack(known_old),
                 official_02g_to_03g=pack(known_current),official_snapshot_reciprocal=official_pair,
                 legacy_proteome=rel(legacy),legacy_proteome_url=LEGACY_PEP,legacy_proteome_sha256=source_hashes[1],
                 legacy_peptide_count=len(old_proteins),legacy_peptide_coordinates=pack(x[1] for x in old_proteins),
                 legacy_isoforms_exact_to_E=pack(exact_e),provider_model_check_state=pre,
                 model_evidence="official_crosswalk_gene_ID_only;legacy_E_exact_translation" if exact_e else
                                "official_crosswalk_gene_ID_only;no_legacy_E_exact_translation",
                 mapping_scope="strict_cohort_and_identifiers_listed_in_GrainGenes_2024_snapshot")
        if official_pair and r["reverse_verified"] and r["unique_in_95"]:
            r.update(analysis_eligible=True,mapping_state="eligible_official_and_provider")
        elif (known_old and known_old!={old}) or (known_current and known_current!={g}):
            r.update(analysis_eligible=False,mapping_state="official_crosswalk_ambiguous_or_conflicting")
        elif r["analysis_eligible"]:
            r.update(model_evidence="provider_reciprocal_locus_alias_with_chr_and_strand")


def profile_stats(values):
    finite = {s:v for s,v in values.items() if v is not None}
    peak = max(finite.values(),default=None)
    peaks = tuple(s for s,v in finite.items() if v==peak) if peak else ()
    organs = tuple(o for o,stages in STAGES.items() if set(stages).intersection(peaks))
    organ_means = {o:mean(values[s] for s in stages) if all(values[s] is not None for s in stages) else NA
                   for o,stages in STAGES.items()}
    complete = len(finite)==len(ORDER)
    tau = sum(1-v/max(organ_means.values()) for v in organ_means.values())/4 if complete and peak>=1 else NA
    return dict(observed_points=len(finite),complete=complete,peak_TPM=peak if peak is not None else NA,
        peak_stages=";".join(peaks) or NA,peak_organs=";".join(organs) or NA,
        peak_tied_stages=len(peaks),peak_tied_organs=len(organs),stages_gt0=sum(v>0 for v in finite.values()),
        stages_ge1=sum(v>=1 for v in finite.values()),all_zero=complete and peak==0,
        preference_eligible=complete and peak>=1,tau_5_organs=tau,**{f"{o}_mean_TPM":v for o,v in organ_means.items()})


def main():
    forward = unique(rows(ENTRY/"expression_id_mapping.tsv"),lambda r:r["gene_id"])
    profiles = unique(rows(ENTRY/"Ta_developmental_expression.tsv"),lambda r:(r["gene_id"],r["organ_stage"]))
    loci = sorted((r for r in strict_loci().values() if r["species_id"]=="Ta"),
                 key=lambda r:(r["SDR_family"],r["subgenome"],r["gene_id"]))
    assert set(forward)=={r["gene_id"] for r in loci} and len(loci)==95
    lookup = {}
    for path in sorted((ENTRY/"public_receipts").glob("expression_*.json")):
        payload = json_read(path)
        data = payload["data"]
        assert payload["success"] and data["project"]==PROJECT
        by_alias = unique(data["results"],lambda r:r["gene_id"])
        for gene,old in data["genes_converted"].items():
            assert gene not in lookup and old==forward[gene]["source_gene_id"]
            points = unique(by_alias[old]["points"],lambda r:r["label"])
            assert set(points)==set(ORDER)
            for stage,point in points.items():
                original = profiles[gene,stage]
                assert float(original["mean_TPM"])==point["value"] and float(original["provider_SD"])==point["std"]
                assert isfinite(point["value"]) and isfinite(point["std"]) and min(point["value"],point["std"])>=0
            lookup[gene] = points
    cohort_alias_counts = Counter(r["source_gene_id"] for r in forward.values())
    with ThreadPoolExecutor(6) as pool:
        audits = list(pool.map(lambda r:audit_alias(r,forward[r["gene_id"]],cohort_alias_counts),loci))
    reconcile_official(audits,loci)
    table("expression_id_mapping_audit",audits)
    audits = unique(audits,lambda r:r["gene_id"])
    metadata = [dict(organ_stage=s,organ=o,zadoks_stage=s.rsplit("Z",1)[1],order=ORDER.index(s)+1,
                     species="Triticum aestivum",cultivar="Chinese Spring",study="PRJEB5314",
                     assay="RNA-seq paired atlas",value_unit="TPM",dispersion="provider_SD",
                     replicates_per_stage=2,replicate_count_basis="published reuse of atlas, not observed quantification input",
                     replicates_available=False)
                for o,stages in STAGES.items() for s in stages]
    table("sample_metadata",metadata)
    table("atlas_study_run_metadata",list(rows(ENTRY/"public_receipts/PRJEB5314_runs.tsv")))
    long, wide, logs, zs, summaries = [],[],[],[],[]
    for locus in loci:
        g = locus["gene_id"]
        identity = {k:audits[g][k] for k in (KEY,"gene_id","family","subgenome","source_gene_id")}
        values = {}
        for s in ORDER:
            row = profiles.get((g,s),{})
            literal, sd = row.get("mean_TPM",NA),row.get("provider_SD",NA)
            value = float(literal) if audits[g]["analysis_eligible"] and literal not in (NA,"") else None
            values[s] = value
            state = (audits[g]["mapping_state"] if not audits[g]["analysis_eligible"] else
                     "profile_not_obtained" if g not in lookup else
                     "stage_value_missing" if value is None else "measured_zero" if value==0 else "observed_positive")
            long.append(dict(identity,organ_stage=s,organ=s.split("_")[0],raw_mean_TPM=literal,raw_provider_SD=sd,
                mean_TPM=literal if value is not None else NA,provider_SD=sd if value is not None else NA,
                state=state,project=PROJECT,receipt=row.get("source",NA)))
        log = {s:log2(v+1) if v is not None else NA for s,v in values.items()}
        moments = (mean(log.values()),pstdev(log.values())) if all(v!=NA for v in log.values()) else (None,0)
        wide.append(dict(identity,**{s:profiles[g,s]["mean_TPM"] if v is not None else NA for s,v in values.items()}))
        logs.append(dict(identity,**log))
        zs.append(dict(identity,**{s:(v-moments[0])/moments[1] if moments[1]>0 else NA for s,v in log.items()}))
        summaries.append(dict(identity,**profile_stats(values)))
    table("expression_long",long)
    table("expression_matrix",wide)
    table("expression_matrix_log2",logs)
    table("expression_matrix_z",zs)
    table("expression_qc",[dict(state=k,points=v) for k,v in sorted(Counter(r["state"] for r in long).items())])
    table("gene_expression_summary",summaries)
    table("focal_SDR117E_expression",[r for r in long if r["gene_id"] in FOCAL[:2]])
    table("TaFAR4_expression",[r for r in long if r["gene_id"]==FAR4])
    tissue, stage_stats, family_stats = [],[],[]
    for f in FAMILIES:
        group = [r for r in summaries if r["family"]==f]
        complete = [r for r in group if r["complete"]]
        detected = [r for r in complete if r["preference_eligible"]]
        family_stats.append(dict(family=f,frozen_loci=len(group),complete=len(complete),max_ge1=len(detected),
            all_zero=sum(r["all_zero"] for r in complete),low_nonzero=len(complete)-len(detected)-sum(r["all_zero"] for r in complete),
            median_breadth_ge1=median(r["stages_ge1"] for r in complete) if complete else NA,
            median_tau=median(r["tau_5_organs"] for r in detected) if detected else NA))
        for o in STAGES:
            tissue.append(dict(family=f,organ=o,frozen_loci=len(group),complete=len(complete),peak_ge1=len(detected),
                peak_organ_ge1_n=sum(o in r["peak_organs"].split(";") for r in detected),
                peak_organ_positive_n=sum(o in r["peak_organs"].split(";") for r in complete),
                peak_organ_multiorgan_tie_n=sum(o in r["peak_organs"].split(";") and r["peak_tied_organs"]>1 for r in detected)))
        for s in ORDER:
            tpms = sorted(float(r["mean_TPM"]) for r in long if r["family"]==f and r["organ_stage"]==s and r["mean_TPM"]!=NA)
            stage_stats.append(dict(family=f,organ_stage=s,available=len(tpms),missing=len(group)-len(tpms),
                measured_zero=sum(v==0 for v in tpms),ge1=sum(v>=1 for v in tpms),median_TPM=median(tpms) if tpms else NA,
                max_TPM=max(tpms,default=NA)))
    table("family_expression_summary",family_stats)
    table("tissue_expression_preference",tissue)
    table("stage_expression_summary",stage_stats)
    by_gene_stage = unique(long,lambda r:(r["gene_id"],r["organ_stage"]))
    gene_summary = unique(summaries,lambda r:r["gene_id"])
    triads, comparison = [],[]
    for group in rows(ARCH/"ABD_homeolog_groups.tsv"):
        if group["cohort"]!="strict" or group["group_status"]!="triad" or group["edges"]!="3":
            continue
        ids = {s:group[s] for s in "ABD"}
        assert all(g in audits and audits[g]["subgenome"]==s and audits[g]["family"]==group["family"] for s,g in ids.items())
        eligible = all(gene_summary[g]["complete"] for g in ids.values())
        peaks = [set(gene_summary[g]["peak_organs"].split(";"))-{NA} for g in ids.values()]
        triads.append(dict(group,expression_eligible=eligible,shared_peak_organ=";".join(sorted(set.intersection(*peaks))) or NA))
        for stage in ORDER:
            data = {s:by_gene_stage[g,stage]["mean_TPM"] for s,g in ids.items()}
            total = sum(map(float,data.values())) if eligible else None
            shares = {f"{s}_share":float(data[s])/total if total is not None and total>=1 else NA for s in data}
            leaders = [s for s,v in data.items() if total is not None and total>=1 and isclose(float(v),max(map(float,data.values())),abs_tol=1e-12)]
            comparison.append(dict(group_id=group["group_id"],family=group["family"],organ_stage=stage,**ids,
                **{f"{s}_TPM":data[s] for s in data},total_TPM=total if total is not None else NA,**shares,
                largest_share=";".join(leaders) or NA,eligibility="descriptive" if leaders else
                "below_total_TPM_1" if eligible else "incomplete_triad"))
    table("homoeolog_group_audit",triads)
    table("homoeolog_expression_comparison",comparison)
    print("表达映射、15 时期汇总及三元组比较完成。",Counter(a["mapping_state"] for a in audits.values()),flush=True)


if __name__=="__main__":
    main()
