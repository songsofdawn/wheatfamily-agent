"""执行实际预验证、316 座模型审计及全量统计。"""

from collections import Counter
import json
import subprocess
import sys
from time import perf_counter

import Bio

from historical import check_tree, evidence_audit, load_history, verify_sequence_map
from shared import (BASE, CACHE, NA, OUT, ROOT, SPECIES, STRICT, archive_receipt, compact, configurations, dump,
                    freeze, rel, rows, sha_file, write_table)
from statistics_tables import distribution, summarize
from structure import base_row, structure_locus

EXCEPTION_FIELDS = ("species_id","stable_locus_key","gene_id","family","transcript_id","scope","code","detail","source")


def exception(row,tid,scope,code,detail,source):
    return dict(species_id=row["species_id"],stable_locus_key=row["stable_locus_key"],gene_id=row["gene_id"],
                family=row["SDR_family"],transcript_id=tid,scope=scope,code=code,detail=detail,source=source)


def select_samples(frozen, asset):
    samples = {}
    selections = (("positive",lambda r:r["strand"]=="+"),("negative",lambda r:r["strand"]=="-"),
                  ("nonrepresentative_evidence",lambda r:r["evidence_transcript_id"]!=r["representative_transcript_id"]),
                  ("unplaced",lambda r:asset["component"].get(r["chromosome"],[NA])[0]=="unplaced"))
    for label,condition in selections:
        sample = next((x for x in frozen if condition(x)),None)
        if sample:
            samples.setdefault(sample["stable_locus_key"],[]).append(label)
    sample = max(frozen,key=lambda r:int(r["isoform_count"]))
    samples.setdefault(sample["stable_locus_key"],[]).append("max_isoforms")
    return samples


def prevalidate(frozen,asset,history):
    observed, preview = {}, []
    samples = select_samples(frozen,asset)
    for row in frozen:
        key = row["stable_locus_key"]
        if key not in samples:
            continue
        locus,models,errors = structure_locus(row,asset,history)
        observed[key] = (locus,models,errors)
        main = next((f for f in models if f["transcript_id"]==row["evidence_transcript_id"]),{})
        preview.append(dict(species_id=row["species_id"],stable_locus_key=key,selection=compact(samples[key]),
                            chromosome=locus.get("chromosome",NA),strand=locus.get("strand",NA),sequence_type=locus.get("sequence_type",NA),
                            gff_gene_id=locus.get("raw_gff_gene_id",NA),gff_transcript_id=main.get("raw_gff_transcript_id",NA),
                            cds_id=main.get("cds_fasta_id",NA),protein_id=main.get("protein_fasta_id",NA),
                            transcript_count=len(models),split_codon_junction=any(p in {"1","2"} for p in main.get("observed_phases","").split(";")[1:]),
                            utr5=main.get("utr5_state",NA),utr3=main.get("utr3_state",NA),
                            first_phase=main.get("first_phase",NA),alternative_review_n=sum(m["model_qc"]!="PASS" for m in models if m is not main),
                            alternative_issue_codes=compact(sorted({i for m in models if m is not main for i in
                                                                m["issue_codes"].split(";") if i!=NA})),
                            primary_model_qc=main.get("model_qc",NA),detail=main.get("issue_codes",NA),
                            status="PASS" if locus["locus_mapping_status"]=="MATCH" and main.get("official_id_ok") else "REVIEW",
                            source=locus["source_gff3"]))
    return observed,preview


def calculate_locus(r,asset,locus,isoforms,errors,history,map_history,tree,pfam,tables):
    key = r["stable_locus_key"]
    frozen = {k:r[k] for k in ("evidence_transcript_id","evidence_protein_id","evidence_cds_id",
                              "representative_transcript_id","representative_protein_id","representative_rule")}
    locus.update(frozen)
    iv = {m["transcript_id"]:m for m in isoforms}
    e = iv.get(r["evidence_transcript_id"],{})
    p = iv.get(r["representative_transcript_id"],{})
    tree_info, aligned, saved = check_tree(locus,iv,tree.get(key))
    tree_id = tree_info.get("tree_transcript_id",NA)
    keys = {k:r[k] for k in ("species_id","stable_locus_key","gene_id","assembly_version","annotation_version","SDR_family")}
    arch = {}
    for m in isoforms:
        tid = m["transcript_id"]
        same = [label for label,ref in (("evidence",r["evidence_transcript_id"]),("representative",r["representative_transcript_id"]),
                                       ("actual_tree",tree_id)) if tid==ref]
        hist = history.get((key,tid))
        pid = m.get("protein_fasta_id",NA)
        protein = asset["protein"].get(pid) if pid not in asset["duplicate_protein"] else None
        model_arch,domains,motifs = evidence_audit(m,protein,hist,aligned if tid==tree_id else None,saved,pfam,same or ["alternative"])
        m |= dict(is_evidence="evidence" in same,is_representative="representative" in same,is_tree_input="actual_tree" in same)
        arch[tid] = model_arch
        tables["motif_domain_evidence"].append(model_arch)
        tables["domain_hits"].extend(domains)
        tables["motif_occurrences"].extend(motifs)
        mp = verify_sequence_map(m,map_history.get((key,tid),[]))
        flags = [k for k,v in mp.items() if v is False]
        for code in [*m["issue_codes"].split(";"),*flags]:
            if code!=NA:
                tables["exceptions"].append(exception(r,tid,"model",code,m["model_qc"],m["source_gff3"]))
        if model_arch["domain_status"] in {"historical_hash_conflict","domain_coordinate_or_registry_conflict","evidence_unavailable"}:
            tables["exceptions"].append(exception(r,tid,"domain",model_arch["domain_status"],model_arch["domain_errors"],model_arch["source"]))
        if model_arch["archived_motifs_agree"] is False:
            tables["exceptions"].append(exception(r,tid,"motif","historical_motif_coordinate_difference",tree_info["tip_id"],tree_info["source_msa"]))
        tables["id_mapping_audit"].append(keys|{k:m.get(k,NA) for k in
            ("raw_gff_gene_id","raw_gff_transcript_id","transcript_id","transcript_key","cds_fasta_id","protein_fasta_id",
             "official_cds_sha256","official_protein_sha256","official_id_ok","is_evidence","is_representative","is_tree_input",
             "source_gff3","source_cds","source_protein")} | mp | dict(
            historical_source=hist.get("source_file",NA) if hist else NA,historical_record=hist.get("source_record_id",NA) if hist else NA))
    tables["isoform_features"].extend(isoforms)
    for target,cols in (("cds_reconstruction_audit",("cds_fasta_id","strand","cds_coordinates_phase","cds_nt",
                       "official_cds_sha256","rebuilt_sha256","cds_exact","first_phase","observed_phases","expected_phases",
                       "phase_status","frame_status","ambiguous_nt","source_genome","source_gff3","source_cds")),
                       ("protein_translation_audit",("cds_fasta_id","protein_fasta_id","start_codon","stop_codon","internal_stops",
                        "codon_remainder","ambiguous_aa","translated_aa","protein_aa","translated_sha256","terminal_star_removed",
                        "official_protein_sha256","protein_exact","official_translation_exact","complete_model",
                        "alternative_start_only_diagnostic","frozen_translation_status","source_protein","source_cds"))):
        tables[target].extend(keys|{k:m.get(k,NA) for k in ("transcript_id","transcript_key","model_qc","issue_codes",*cols)}
                              for m in isoforms)
    for tid,code,detail in errors:
        tables["exceptions"].append(exception(r,tid,"model",code,detail,locus["source_gff3"]))
    if locus.get("observed_coding_transcript_count",0)!=int(r["isoform_count"]):
        tables["exceptions"].append(exception(r,NA,"locus","coding_isoform_count_differs",
            f"GFF3 CDS-backed={locus.get('observed_coding_transcript_count',0)}, frozen={r['isoform_count']}",locus["source_gff3"]))
    locus_ok = locus["locus_mapping_status"]=="MATCH"
    e_ids = (e.get("protein_fasta_id"),e.get("cds_fasta_id"))==(r["evidence_protein_id"],r["evidence_cds_id"])
    p_ids = p.get("protein_fasta_id")==r["representative_protein_id"]
    for label,good in (("coordinate",locus_ok),("evidence_id",e_ids),("representative_id",p_ids)):
        if not good:
            tables["exceptions"].append(exception(r,NA,"locus",f"{label}_mapping_unresolved",locus["locus_mapping_status"],locus["source_gff3"]))
    if tree_info["status"]!="MATCH":
        tables["exceptions"].append(exception(r,tree_id,"tree",tree_info["status"],tree_info["tip_id"],tree_info.get("source_tree",NA)))
    main_domain = arch.get(r["evidence_transcript_id"],{})
    alternatives = [m for m in isoforms if not (m["is_evidence"] or m["is_representative"])]
    statuses = Counter(m["model_qc"] for m in alternatives)
    checks = dict(locus_mapping_status=locus["locus_mapping_status"],evidence_model_qc=e.get("model_qc",NA) if e_ids else "ID_REVIEW",
                  representative_model_qc=p.get("model_qc",NA) if p_ids else "ID_REVIEW",
                  alternative_isoform_qc=compact(f"{k}={v}" for k,v in sorted(statuses.items())),
                  tree_input_qc=tree_info["status"],structure_analysis_eligible=locus_ok and e_ids and bool(e.get("structure_eligible")),
                  domain_analysis_eligible=e_ids and main_domain.get("domain_status") in
                       {"GA_supported","subthreshold_only","not_detected_in_archived_search"},
                  chromosome_analysis_eligible=locus_ok and locus.get("sequence_type") in {"chromosome","unplaced","other","organelle"},
                  codon_analysis_eligible=locus_ok and e_ids and bool(e.get("codon_eligible")),
                  evidence_sequence_sha256=e.get("official_protein_sha256",NA),
                  representative_sequence_sha256=p.get("official_protein_sha256",NA))
    tables["analysis_eligibility"].append(keys|checks)
    tables["tree_tip_reconciliation"].append(keys|frozen|tree_info)
    sensitivity = dict(keys,evidence_transcript_id=r["evidence_transcript_id"],representative_transcript_id=r["representative_transcript_id"],
                       tree_transcript_id=tree_id,same_transcript=r["evidence_transcript_id"]==r["representative_transcript_id"],
                       evidence_protein_sha256=e.get("official_protein_sha256",NA),representative_protein_sha256=p.get("official_protein_sha256",NA),
                       same_protein=(e.get("official_protein_sha256")==p.get("official_protein_sha256")) if e.get("official_protein_sha256",NA)!=NA
                       and p.get("official_protein_sha256",NA)!=NA else NA,model_pair_evaluable=e_ids and p_ids)
    for field in ("exon_count","intron_count","cds_nt","protein_aa","cds_parts"):
        a,b = e.get(field,NA),p.get(field,NA)
        sensitivity.update({f"evidence_{field}":a,f"representative_{field}":b,
                            f"representative_minus_evidence_{field}":b-a if isinstance(a,int) and isinstance(b,int) else NA})
    tables["isoform_sensitivity"].append(sensitivity)
    locus.update(checks,tree_tip_id=tree_info["tip_id"],tree_transcript_id=tree_id,
                 tree_protein_id=tree_info.get("tree_original_id",NA),tree_sequence_sha256=tree_info.get("actual_input_sha256",NA),
                 evidence_gff_transcript_id=e.get("raw_gff_transcript_id",NA),representative_gff_transcript_id=p.get("raw_gff_transcript_id",NA))
    for field in ("exon_count","intron_count","cds_nt","protein_aa","phase_status","cds_exact","protein_exact",
                  "utr5_state","utr3_state","cds_coordinates_phase","exon_coordinates","domain_status"):
        locus[f"evidence_{field}"]=e.get(field,main_domain.get(field,NA))
    tables["locus_features"].append(locus)


def record_blocked(species,target,receipt,detail,history,mapping,pfam,tables):
    _,sources = configurations()[species]
    tables["species_adapter_audit"].append(receipt|dict(adapter_status="BLOCKED",adapter_detail=detail))
    for r in target:
        locus=base_row(r,{"sources":sources})|dict(chromosome=r["chromosome"],locus_mapping_status="species_branch_blocked")
        calculate_locus(r,{},locus,[],[(NA,"species_branch_blocked",detail)],history,mapping,{},pfam,tables)


def main():
    start = perf_counter()
    frozen = freeze()
    archive = archive_receipt()
    history,mapping,trees,extras,pfam = load_history(frozen)
    tables = {n:[] for n in ("locus_features","isoform_features","id_mapping_audit","cds_reconstruction_audit",
        "protein_translation_audit","tree_tip_reconciliation","motif_domain_evidence","chromosome_denominators",
        "isoform_sensitivity","analysis_eligibility","exceptions","adapter_test_results","species_adapter_audit","domain_hits","motif_occurrences")}
    diagnostics = {row["species_id"]:row for row in rows(OUT/"species_input_run.tsv")}
    manifest_rows = list(rows(OUT/"input_manifest.tsv"))
    for species in SPECIES:
        target = [r for r in frozen if r["species_id"]==species]
        receipt = diagnostics[species]
        if receipt["input_status"]!="PASS":
            record_blocked(species,target,receipt,receipt["detail"],history,mapping,pfam,tables)
            continue
        path = CACHE/f"{species}.json"
        token_path = CACHE/f"{species}.receipt.json"
        if not path.is_file() or not token_path.is_file():
            record_blocked(species,target,receipt,"缺材料缓存或回执，须重新提取",history,mapping,pfam,tables)
            continue
        token = json.loads(token_path.read_text(encoding="utf8"))
        expected = {r["path"]:r["sha256"] for r in [*archive,*[q for q in manifest_rows if q.get("species_id")==species]]}
        expected.update({rel(OUT/name):sha_file(OUT/name) for name in ("shared.py","adapters.py","prepare_inputs.py")})
        if sha_file(path)!=receipt["payload_sha256"] or token["inputs"]!=expected:
            record_blocked(species,target,receipt,"缓存程序或内容指纹冲突，须重新提取",history,mapping,pfam,tables)
            continue
        asset = json.loads(path.read_text(encoding="utf8"))
        preview,test = prevalidate(target,asset,history)
        adapter_ok = int(receipt["main_ena_matches"])==int(receipt["main_chromosomes"]) and any(r["status"]=="PASS" for r in test)
        tables["adapter_test_results"].extend(test)
        if not adapter_ok:
            record_blocked(species,target,receipt,"官方 ID/组装预验证未通过",history,mapping,pfam,tables)
            continue
        tables["species_adapter_audit"].append(receipt|dict(adapter_status="PASS",
                                           target_sample_n=len(test),target_sample_mapping_pass=sum(r["status"]=="PASS" for r in test)))
        tables["chromosome_denominators"].extend(asset["denominators"])
        for r in target:
            key = r["stable_locus_key"]
            locus,models,errors = preview[key] if key in preview else structure_locus(r,asset,history)
            calculate_locus(r,asset,locus,models,errors,history,mapping,trees,pfam,tables)
        print(f"{species} 实际适配 {len(test)} 座，完成 {len(target)} 座",flush=True)
    loci = tables["locus_features"]
    if len(loci)!=316 or {r["stable_locus_key"] for r in loci}!={r["stable_locus_key"] for r in frozen}:
        raise ValueError("结果主表与冻结队列不一致")
    den = tables["chromosome_denominators"]
    tables["family_distribution"] = distribution(loci,den)
    tables["species_family_summary"],tables["trait_statistics"] = summarize(
        loci,tables["isoform_features"],tables["motif_domain_evidence"],tables["family_distribution"])
    tables["tree_auxiliary_tips"] = extras
    align_sites = {}
    tree_n = Counter(r["SDR_family"] for r in tables["tree_tip_reconciliation"]
                     if r["status"] in {"MATCH","historical_tree_isoform_differs"})
    for hit in tables["motif_occurrences"]:
        if hit["msa_start"]!=NA:
            site=tuple(hit[k] for k in ("SDR_family","pattern","msa_start","msa_end"))
            align_sites.setdefault(site,set()).add(hit["stable_locus_key"])
    tables["homologous_motif_sites"] = [dict(family=f,pattern=pattern,msa_start=lo,msa_end=hi,strict_tips_with_pattern=len(keys),
                  evaluable_tree_tips=tree_n[f],fraction=len(keys)/tree_n[f],stable_locus_keys=compact(sorted(keys)))
                  for (f,pattern,lo,hi),keys in sorted(align_sites.items())]
    for name,data in tables.items():
        write_table(f"{name}.tsv",data,EXCEPTION_FIELDS if name=="exceptions" else ())
    head = subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()
    blocked = [r["species_id"] for r in tables["species_adapter_audit"] if r["adapter_status"]=="BLOCKED"]
    dump(OUT/"run_manifest.json",dict(phase="05B-2",baseline=BASE,head=head,
         status="PARTIAL" if blocked else "COMPUTED_AWAITING_FINAL_VALIDATION", blocked_species=blocked,
         command="python -B -X utf8 projects/SDR/phase05b/expansion/run_expansion.py",python=sys.version.split()[0],
         biopython=Bio.__version__,scope="strict_316_only",input_manifest_sha256=sha_file(OUT/"input_manifest.tsv"),
         frozen_sha256=sha_file(STRICT),code_sha256={p.name:sha_file(p) for p in sorted(OUT.glob("*.py"))},
         denominator="Phase05B-1 gene ID dedup with CDS, protein and legal phase values, no phase continuity constraint",
         motif_matching="Phase03C overlapping regex lookahead, MSA only for exact actual tree isoform",
         analysis_seconds=round(perf_counter()-start,3),table_rows={k:len(v) for k,v in tables.items()}))


if __name__=="__main__":
    main()
