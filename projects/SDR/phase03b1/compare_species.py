"""在统一分母下比较物种，并以局部对照排查参考库覆盖缺口。"""
from collections import Counter, defaultdict
import json
from statistics import median

from classify_species import FORMAL, MODEL_LEVELS, hit_family, homology, load_blast, write
from inputs import (A, A1, OUT, ROOT, RULES, RUN, dump, fasta, need, read_snapshot, read_species, sha256, table)
from families.build_reference_catalog import write_fasta
from families.run_blast_search import run_blast


COMPARISON = OUT/"comparison"
STATUSES = ("high_confidence","probable","ambiguous","rejected")
ADMITTED = {"high_confidence","probable"}
FOCUS = ("SDR108E","SDR115E","SDR110C","SDR12C","SDR65C","SDR7C","SDR1E","SDR50E","SDR93E")


def vals(x):
    return set(x.replace(",",";").split(";")) - {"NA","","Unclassified"}


def baseline():
    historic = {r["gene_id"]:r for r in table(A1/"Ta_SDR_audited_classification.tsv")}
    model_alerts = {r["gene_id"] for r in table(A1/"model_anomaly_audit.tsv")}
    archive = list(table(A/"Ta_SDR_final_classification.tsv"))
    local = defaultdict(list)
    for r in table(A/"Ta_SDR_member_evidence.tsv"):
        local[r["gene_id"]].append(r)
    historical_meta = {r["reference_id"]:r for r in table(OUT/"../phase02b/reference/sdr_reference_metadata.tsv")}
    boundary = {"SDR108E","SDR115E"}
    blast = defaultdict(list)
    for h in load_blast(A/"runs/expanded_blast/blast.tsv"):
        if historical_meta[h["query_id"]]["family"] in boundary:
            blast[h["protein_id"]].append(h)
    model_map = {r["model"]:r["family"] for r in table(A/"Ta_SDR_model_policy.tsv")}
    hmm = defaultdict(set)
    for h in table(A/"runs/family.tsv"):
        family = model_map[h["model"]]
        if family in boundary:
            hmm[h["protein_id"]].add(family)
    mapped, _, qc = read_species("Ta")
    del mapped
    analyses = []
    for r in archive:
        gid = r["gene_id"]
        line = historic[gid]
        need(line["original_status"]==r["identity_status"],f"Ta 历史基线审计不符：{gid}")
        by_pid = {p["protein_id"]:p for p in local[gid]}
        representative = by_pid[r["representative_protein"]]
        family = r["family_call"]
        identity = line["audited_status"]
        hypotheses = set.union(*(vals(i["family_evidence"]) | vals(i["family_call"]) for i in local[gid]))
        confidence = ("formal_supported" if FORMAL.fullmatch(family) and r["family_confidence"]=="convergent" else
                    "formal_provisional" if FORMAL.fullmatch(family) else
                    "historical_reference_group" if family!="NA" else "family_unassigned") if identity in ADMITTED else (
                    "unresolved_identity" if identity=="ambiguous" else "not_admitted")
        contrasts = [hit_family(blast[pid],historical_meta) for pid in by_pid]
        both = [x for x in contrasts if boundary <= x.keys()]
        close = any(abs(x["SDR108E"]["bitscore"]-x["SDR115E"]["bitscore"])<=RULES["homology_score_margin"] for x in both)
        analyses.append(dict(species="Ta",gene_id=gid,seqid=r["seqid"],family_assignment=family,family_confidence=confidence,
            identity_status=identity,v03_status=r["identity_status"],protein_length=representative["protein_length"],
            family_hypotheses=";".join(sorted(hypotheses)) or "NA",protein_isoforms=r["protein_isoforms"],
            hit_isoforms=r["hit_isoforms"],any_isoform_model_warning=str(gid in model_alerts),
            model_integrity="historical_anomaly_flag" if gid in model_alerts else "historical_no_alert",
            focal_protein=representative["protein_id"],best_sdr_species="NA",
            supplemental_negative_dominant="NA",supplemental_concordant_review=str(line["audited_status"]=="rejected"),
            boundary_both_qualified=str(bool(both)),boundary_close=str(close),
            boundary_hmm_both_reported=str(any(boundary <= hmm[pid] for pid in by_pid))))
    need(len(analyses)==len(historic) and {r["gene_id"] for r in analyses}==historic.keys(),"Ta 历史基线基因座不全")
    return analyses,qc


def compare_queries():
    bc = {"expanded_positive":"expanded_blast","v03_negative":"negative_blast","supplemental_negative":"hard_negative"}
    out = []
    for name,prior in bc.items():
        newer = OUT/"config"/f"{name}.fasta"
        older = A/"runs"/prior/"blast_queries.fasta"
        n, o = dict(fasta(newer)),dict(fasta(older))
        out.append(dict(cohort=name,new_query_count=len(n),historical_query_count=len(o),
               exact_ID_and_sequence_set_match=n==o,new_sha256=sha256(newer),historical_sha256=sha256(older),
               new_only=";".join(sorted(n.keys()-o.keys())) or "NA", historical_only=";".join(sorted(o.keys()-n.keys())) or "NA",
               changed_shared_sequences=sum(n[k]!=o[k] for k in n.keys()&o.keys())))
    write(COMPARISON/"historical_baseline_query_comparison.tsv",out)
    return out


def gap_panel(species_rows):
    folder = RUN/"reference_gaps"
    folder.mkdir(parents=True,exist_ok=True)
    meta, seqs = {}, {}
    for sid, candidates in species_rows.items():
        gp = {r["gene_id"] for r in candidates if r["gap_reference_candidate"]=="True"}
        folder_s = OUT/"results"/sid
        full = dict(fasta(folder_s/"candidate_proteins.fasta"))
        chosen = {}
        for r in table(folder_s/"member_evidence.tsv"):
            gid = r["gene_id"]
            if not (gid in gp and r["core_pfam"]!="NA" and r["positive_query"]=="NA" and r["identity_status"]!="rejected" and
                    r["far_architecture"]=="False" and r["competing_pfam"]=="NA"):
                continue
            length = int(r["protein_length"])
            score = (r["identity_status"] in ADMITTED, r["integrity"]=="no_detected_disruption", length, r["protein_id"])
            if gid not in chosen or score>chosen[gid][0]:
                chosen[gid] = score,r
        need(chosen.keys()==gp,f"{sid} 参考覆盖缺口的异构体集合无法重现")
        for gid,(_,r) in sorted(chosen.items()):
            tag = f"{sid}_{len(meta)+1:05d}"
            pid = r["protein_id"]
            seqs[tag] = full[pid]
            meta[tag] = dict(panel_id=tag, species=sid,gene_id=gid,protein_id=pid,identity_status=r["identity_status"],
                             core_pfam=r["core_pfam"],model_integrity=r["model_integrity"],
                             protein_length=r["protein_length"],best_raw_reference=r["best_sdr_reference"])
    write(COMPARISON/"reference_gap_candidates.tsv",meta.values(),
          "panel_id species gene_id protein_id identity_status core_pfam model_integrity protein_length best_raw_reference".split())
    pairs, components = [], []
    if seqs:
        write_fasta(folder/"gap_panel.fasta",seqs.items())
        hits, cmd = run_blast(ROOT,seqs,seqs,folder,RULES)
        dump(folder/"commands.json",cmd)
        links = defaultdict(set)
        unique = set()
        for h in sorted(hits,key=lambda r:(-r["bitscore"],r["query_id"],r["protein_id"])):
            a,b = h["query_id"],h["protein_id"]
            if a==b or meta[a]["species"]==meta[b]["species"] or not homology(h):
                continue
            key = tuple(sorted((a,b)))
            if key in unique:
                continue
            unique.add(key)
            links[a].add(b)
            links[b].add(a)
            pairs.append(dict(query_panel=a,subject_panel=b,query_species=meta[a]["species"],subject_species=meta[b]["species"],
                query_gene=meta[a]["gene_id"],subject_gene=meta[b]["gene_id"],identity=h["pident"],
                query_coverage=h["query_coverage"],subject_coverage=h["target_coverage"],bitscore=h["bitscore"],evalue=h["evalue"]))
        visited = set()
        for a in sorted(links):
            pending, members = [a],set()
            while pending:
                b = pending.pop()
                if b not in members:
                    members.add(b)
                    pending.extend(links[b]-members)
            if members & visited:
                continue
            visited.update(members)
            components.append(dict(component=f"gap{len(components)+1:03}",n_loci=len(members),
               species=";".join(sorted({meta[x]["species"] for x in members})), members=";".join(sorted(members)),
               interpretation="cross_species_local_similarity_replay_queue"))
    write(COMPARISON/"reference_gap_local_pairs.tsv",pairs,
          "query_panel subject_panel query_species subject_species query_gene subject_gene identity query_coverage subject_coverage bitscore evalue".split())
    write(COMPARISON/"reference_gap_components.tsv",components,"component n_loci species members interpretation".split())
    return dict(panel_loci=len(meta), cross_species_pairs=len(pairs), local_components=len(components))


def summarize(snap, do_gap=True):
    species_ids = snap["selected_species"]
    inv = {r["species"]:r for r in table(OUT/"species_selection/phase01_species_inventory.tsv")}
    species_rows, qc = {}, {}
    confidence, model_quality, summary, chromosome, family_rows, bias, transit = [],[],[],[],[],[],[]
    baseline_loci, qc["Ta"] = baseline()
    species_rows["Ta"] = baseline_loci
    for sid in species_ids:
        qc[sid] = json.loads((OUT/"results"/sid/"quality_control.json").read_bytes())
        species_rows[sid] = [r | {"v03_status":r["identity_status"]} for r in table(OUT/"results"/sid/"final_classification.tsv")]
        candidate = {r["gene_id"]:r for r in table(OUT/"results"/sid/"candidate_union.tsv")}
        members = defaultdict(list)
        src = OUT/"results"/sid
        for r in table(src/"isoform_evidence.tsv"):
            members[r["gene_id"]].append(r)
        need(set(candidate)==set(members)=={r["gene_id"] for r in species_rows[sid]},f"{sid} 跨表对账失败")
        reps = {r["representative_protein"] for r in species_rows[sid]}
        by_pid = {r["protein_id"]:r for rs in members.values() for r in rs if r["protein_id"] in reps}
        raw_direct = {r["protein_id"] for r in table(src/"member_evidence.tsv")}
        fasta_ids = set(dict(fasta(src/"candidate_proteins.fasta")))
        need(raw_direct==fasta_ids=={r["protein_id"] for rs in members.values() for r in rs if r["direct_candidate"]=="True"},
             f"{sid} 候选蛋白与 FASTA 不一致")
        for loc in species_rows[sid]:
            gid,pid = loc["gene_id"],loc["representative_protein"]
            need(pid in by_pid and gid in candidate and loc["identity_status"]==candidate[gid]["identity_status"],
                 f"{sid} 代表蛋白或分类不一致：{gid}")
        final_statuses = Counter(r["identity_status"] for r in species_rows[sid])
        need(dict(final_statuses)==qc[sid]["status_counts"],f"{sid} 身份统计与质控不一致")
        eligible = [by_pid[r["representative_protein"]] for r in species_rows[sid] if r["identity_status"] in ADMITTED]
        reference_lookup = {r["reference_id"]:r for r in table(OUT/"config/query_reference_metadata.tsv")}
        votes = Counter(reference_lookup[r["positive_query"]]["species"] if r["positive_query"]!="NA" else "no_qualified_hit" for r in eligible)
        bias.extend(dict(species=sid, reference_species=k, admitted_representative_loci=v) for k,v in votes.most_common())
        multi_pass = sum(len(vals(r["hmm_families_passed"]))>1 for rs in members.values() for r in rs if r["direct_candidate"]=="True")
        multi_report = sum(len(vals(r["hmm_families_reported"]))>1 for rs in members.values() for r in rs if r["direct_candidate"]=="True")
        multi_loci = {r["gene_id"] for rs in members.values() for r in rs if len(vals(r["hmm_families_passed"]))>1}
        source_n = Counter()
        for row in species_rows[sid]:
            sources = vals(row["supporting_methods"])
            methods = {"Pfam" if k.startswith("pfam") else "FAR" if k.startswith("far") else
                       "BLASTP" if k.startswith("blast") else "FamilyHMM" for k in sources}
            source_n[";".join(sorted(methods))]+=1
        write(src/"candidate_method_combinations.tsv",
              (dict(methods=k,candidate_loci=n) for k,n in sorted(source_n.items())))
        qc[sid]["multipass_family_isoforms"]=multi_pass
        qc[sid]["multireport_family_isoforms"]=multi_report
        qc[sid]["multipass_family_loci"]=len(multi_loci)
    all_families = set(FOCUS)
    for sid, data in species_rows.items():
        need(len({r["gene_id"] for r in data})==len(data),f"{sid} 跨物种输入中有重复基因座")
        all_families |= {r["family_assignment"] for r in data if FORMAL.fullmatch(r["family_assignment"])}
        all_families |= {f for r in data for f in vals(r["family_hypotheses"]) if FORMAL.fullmatch(f)}
    for sid,data in species_rows.items():
        baseline_flag = sid=="Ta"
        s=Counter(r["identity_status"] for r in data)
        prior=Counter(r["v03_status"] for r in data)
        n_admit = sum(s[k] for k in ADMITTED)
        admissible = [r for r in data if r["identity_status"] in ADMITTED]
        hc_imprint = {r["family_assignment"] for r in admissible if FORMAL.fullmatch(r["family_assignment"])}
        reliable_imprint = {r["family_assignment"] for r in admissible if r["family_confidence"]=="formal_supported"}
        d=qc[sid]["protein_coding_loci"]
        gaps = sum(r.get("gap_reference_candidate")=="True" for r in data)
        n_conflicting = sum(r["family_confidence"]=="competing_family_evidence" for r in admissible)
        row=dict(species=sid,scientific_name=inv[sid]["scientific_name"],ploidy=inv[sid]["ploidy"],
            genome_composition=inv[sid]["genome_composition"],assembly=inv[sid]["assembly_version"],
            dataset_role="historical_audited_baseline" if baseline_flag else "uniform_trial",
            official_isoforms=qc[sid]["official_isoforms"],protein_coding_loci=d,total_mapped_loci=qc[sid]["mapped_loci"],
            annotated_gene_features=qc[sid]["gff_gene_features"],candidate_loci=len(data),
            **{k:s[k] for k in STATUSES}, **{"v03_"+k:prior[k] for k in STATUSES},admitted_loci=n_admit,
            formal_SDR_labels=len(hc_imprint), supported_formal_families=len(reliable_imprint),
            family_unassigned_loci=sum(r["family_assignment"]=="NA" for r in admissible),
            family_assignment_competing=n_conflicting,
            historical_group_loci=sum(r["family_confidence"]=="historical_reference_group" for r in admissible),
            model_warning_loci=sum(r["any_isoform_model_warning"]=="True" for r in data),
            candidate_isoforms=sum(int(r["hit_isoforms"]) for r in data),
            candidates_per_1000_coding=round(1000*len(data)/d,3),
            high_confidence_per_1000_coding=round(1000*s["high_confidence"]/d,3))
        summary.append(row)
        model_counts=Counter(r["model_integrity"] for r in data)
        for label in sorted(set(model_counts) | (set() if baseline_flag else MODEL_LEVELS)):
            model_quality.append(dict(species=sid,model_state=label,loci=model_counts[label],
                   admitted_loci=sum(x["model_integrity"]==label and x["identity_status"] in ADMITTED for x in data),
                   full_proteome_internal_stop_isoforms=qc[sid]["internal_stop_isoforms"],
                   warning_definition="Phase03A1_targeted_anomaly_set" if baseline_flag else "profile_coverage_CDS_and_homology_suspicions"))
        model_quality.append(dict(species=sid,model_state="any_isoform_warning",loci=row["model_warning_loci"],
                   admitted_loci=sum(x["any_isoform_model_warning"]=="True" for x in admissible),
                   full_proteome_internal_stop_isoforms=qc[sid]["internal_stop_isoforms"],
                   warning_definition="Phase03A1_targeted_anomaly_set" if baseline_flag else "profile_coverage_CDS_and_homology_suspicions"))
        transit.append(dict(species=sid, admitted_competing_family=n_conflicting if not baseline_flag else "NA",
            ambiguity_fraction=round(s["ambiguous"]/len(data),4), no_qualified_ref_core_domain_loci=gaps if not baseline_flag else "NA",
            multiple_HMM_families_passed_isoforms=qc[sid].get("multipass_family_isoforms","NA"),
            multiple_HMM_families_passed_loci=qc[sid].get("multipass_family_loci","NA"),
            multiple_HMM_families_reported_isoforms=qc[sid].get("multireport_family_isoforms","NA"),
            qualified_SDR108E_and_SDR115E_loci=sum(r.get("boundary_both_qualified")=="True" for r in data),
            close_SDR108E_and_SDR115E_loci=sum(r.get("boundary_close")=="True" for r in data),
            both_boundary_profiles_reported=sum(r.get("boundary_hmm_both_reported")=="True" for r in data),
            supplemental_negative_dominant_loci=sum(r.get("supplemental_negative_dominant")=="True" for r in data) if not baseline_flag else "NA",
            supplemental_negative_concordant_loci=sum(r.get("supplemental_concordant_review")=="True" for r in data) if not baseline_flag else "NA"))
        for (f,kind),n in sorted(Counter((r["family_assignment"],r["family_confidence"]) for r in admissible).items()):
            confidence.append(dict(species=sid,family=f,scope="admitted_assignment",family_confidence=kind,loci=n))
        for family in sorted(all_families):
            assigned = [r for r in admissible if r["family_assignment"]==family]
            ambiguous = [r for r in data if r["identity_status"]=="ambiguous" and family in vals(r["family_hypotheses"])]
            conflict = [r for r in admissible if r["family_confidence"]=="competing_family_evidence" and family in vals(r["family_hypotheses"])]
            lengths = [int(r["protein_length"]) for r in assigned]
            c=Counter(r["identity_status"] for r in assigned)
            family_rows.append(dict(species=sid,family=family,total_assigned=len(assigned),
                high_confidence=c["high_confidence"],probable=c["probable"],ambiguous_hypothesis=len(ambiguous),
                admitted_competing_signal=len(conflict),supported_family=sum(r["family_confidence"]=="formal_supported" for r in assigned),
                provisional_family=sum(r["family_confidence"]=="formal_provisional" for r in assigned),
                min_length=min(lengths) if lengths else "NA",median_length=median(lengths) if lengths else "NA",
                max_length=max(lengths) if lengths else "NA",
                share_of_numbered_assignments=round(len(assigned)/sum(bool(FORMAL.fullmatch(r["family_assignment"])) for r in admissible),5)
                     if hc_imprint else "NA"))
        within = Counter((r["family_assignment"],r["seqid"],r["identity_status"]) for r in admissible if FORMAL.fullmatch(r["family_assignment"]))
        chromosome.extend(dict(species=sid,family=f,seqid=c,status=s,loci=n) for (f,c,s),n in sorted(within.items()))
    for sid in species_rows:
        fc = Counter()
        for r in family_rows:
            if r["species"]==sid and r["total_assigned"]:
                fc[r["family"]]+=r["total_assigned"]
        need(fc==Counter(r["family_assignment"] for r in species_rows[sid] if r["identity_status"] in ADMITTED and FORMAL.fullmatch(r["family_assignment"])),
             f"{sid} 正式编号家族统计和成员表不一致")
    m = compare_queries()
    comparison_rows={"cross_species_SDR_summary":summary,"cross_species_family_counts":family_rows,
        "cross_species_family_confidence":confidence,"cross_species_model_quality":model_quality,
        "cross_species_family_coordinates":chromosome,"reference_species_hit_distribution":bias,"transfer_conflict_metrics":transit}
    for name,data in comparison_rows.items():
        write(COMPARISON/f"{name}.tsv",data)
    gp=gap_panel({s:species_rows[s] for s in species_ids}) if do_gap else {}
    dump(COMPARISON/"comparison_totals.json",dict(summary=summary,gap_panel=gp,transfer_metrics=transit,baseline_queries=m))
    return comparison_rows


if __name__ == "__main__":
    summarize(read_snapshot())
