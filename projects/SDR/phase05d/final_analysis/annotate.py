"""整理 GO、KO、同版编码背景和分域富集。"""
from collections import Counter, defaultdict
import gzip
from math import comb
import re

from download_annotations import DATASETS, GO_ATTRIBUTES, KEGG_MATCHED, mart_rows
from phase_common import (ROOT, SENS, KEY, NA, FAMILIES, attributes, load, pack, rel, rows,
                          sha_file, source_metadata, strict_loci, table, unique)

DOMAINS = ("biological_process","molecular_function","cellular_component")
TESTS = ("ALL",*FAMILIES)
DATA_RELEASE = "Ensembl Plants release 63 BioMart (Jun 2026 archive)"
KEGG_MISMATCH = {"Aet":("ats","GCF_002575655.3","KEGG assembly version differs"),
                 "Tdic":("tdc","GCF_002162155.2","KEGG assembly version differs"),
                 "Tu":("tua","GCF_056163025.1","KEGG assembly differs"),
                 "Td":(NA,NA,"no organism in current KEGG Poales listing"),
                 "Sc":(NA,NA,"no organism in current KEGG Poales listing")}


def evidence_grade(code):
    if code in {"EXP","IDA","IPI","IMP","IGI","IEP","HTP","HDA","HMP","HGI","HEP"}:
        return "source_GO_experimental_code_assay_object_unverified"
    if code in {"ISS","ISO","ISA","ISM","IGC","IBA","IBD","IKR","IRD","RCA"}:
        return "GO_similarity_or_computational_inference"
    return "GO_electronic_annotation" if code=="IEA" else "GO_other_evidence"


def coding_gff(path):
    ids = set()
    with gzip.open(path,"rt",encoding="utf8") as file:
        for line in file:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts)==9 and parts[2]=="gene":
                tags = attributes(parts[8])
                if tags.get("biotype")=="protein_coding":
                    ids.add(tags.get("gene_id") or tags["ID"].removeprefix("gene:"))
    return ids


def hypergeom_tail_overrep(N,K,n,k):
    if k==0:
        return 1.0
    den = comb(N,n)
    return sum(comb(K,j)*comb(N-K,n-j) for j in range(max(k,n-(N-K)),min(K,n)+1))/den


def add_bh(records):
    ordered = sorted(records,key=lambda r:r["p_value"])
    q = 1.0
    for rank,r in reversed(list(enumerate(ordered,1))):
        q = min(q,r["p_value"]*len(ordered)/rank)
        r.update(BH_FDR=q,FDR_le_0_05=q<=.05)
    return ordered


def enrichment(s,domain,term_genes,names,coding,study,eligible_bg,evidence):
    eligible_study = study&eligible_bg
    N,n = len(eligible_bg),len(eligible_study)
    if not n:
        return []
    results = []
    for term,members in sorted(term_genes.items()):
        matched = eligible_study&members
        k,K = len(matched),len(members)
        assert K and K<=N and k<=n
        results.append(dict(species=s,domain=domain,term_id=term,term_name=names[term],study_total=len(study),
              study_effective=n,background_total=len(coding),background_effective=N,study_hits=k,background_hits=K,
              fold_enrichment=(k/n)/(K/N),p_value=hypergeom_tail_overrep(N,K,n,k),hit_gene_ids=pack(matched),
              background_evidence=evidence))
    return add_bh(results)


def linked_pairs(path):
    opener = gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",encoding="utf8") as f:
        for line in f:
            left,right = line.rstrip("\r\n").split("\t",1)
            yield left.split(":")[-1],right.split(":",1)[-1]


def main():
    receipts = unique(load("annotation_resource_receipts"),lambda r:r["resource"])
    gff_notes = unique(load("official_gff_function_notes"),lambda r:r[KEY])
    motifs = unique((r for r in rows(SENS/"motif_domain_evidence.tsv") if "evidence" in r["model_roles"].split(";")),
                    lambda r:r[KEY])
    loci = strict_loci()
    source = source_metadata()
    got, coverage, annotation, background, enrich_go, ko, enrich_ko, kegg_audit = [],[],[],[],[],[],[],[]
    cohort_audit = []

    def available(resource):
        return receipts[resource]["state"]=="retrieved"

    def path(resource):
        assert available(resource),receipts[resource]
        return ROOT/receipts[resource]["path"]

    for s,dataset in DATASETS.items():
        group = {r["gene_id"]:r for r in loci.values() if r["species_id"]==s}
        keyed_annotations = defaultdict(list)
        direct_go = defaultdict(set)
        if available(s+"_GO_target"):
            for rec in mart_rows(path(s+"_GO_target"),GO_ATTRIBUTES):
                g,term,name,domain,code = rec.values()
                assert g in group
                if not term:
                    continue
                assert re.fullmatch(r"GO:\d{7}",term)
                direct_go[g].add((term,name,domain,code))
                r = group[g]
                out = {KEY:r[KEY],"species":s,"gene_id":g,"protein_id":r["evidence_protein_id"],"family":r["SDR_family"],
                    "GO_id":term,"GO_name":name or NA,"GO_domain":domain or NA,"evidence_code":code or NA,
                    "evidence_type":evidence_grade(code),"source":DATA_RELEASE,"dataset":dataset,
                    "mapping_state":"same_assembly_exact_gene_ID_gene_association",
                    "domain_test_eligible":domain in DOMAINS and bool(name)}
                got.append(out)
                keyed_annotations[g].append((term,name,out["evidence_type"],DATA_RELEASE,out["mapping_state"]))
        gff = source[s,"gff3"]
        gff_path = ROOT/gff["local_path"]
        assert sha_file(gff_path)==gff["local_sha256"]
        coding = coding_gff(gff_path)
        mart_genes = {r["ensembl_gene_id"] for r in mart_rows(path(s+"_all_coding"),("ensembl_gene_id",))} if available(s+"_all_coding") else set()
        # 任何 BioMart 与 GFF3 编码集差异均显式登记。已由 GFF3 验证且存在于 BioMart 的蛋白编码座可进入背景。
        eligible = coding&mart_genes
        eligibility = "identical_complete_sets" if coding==mart_genes else "intersection_with_official_coding"
        table(f"background_id_audit_{s}",[dict(gene_id=g,official_gff=g in coding,BioMart=g in mart_genes)
                    for g in sorted(coding^mart_genes)],("gene_id","official_gff","BioMart"))
        terms = {d:defaultdict(set) for d in DOMAINS}
        names, full_go = {},defaultdict(set)
        undefined = set()
        if available(s+"_GO_background") and eligible:
            retrieved = set()
            for rec in mart_rows(path(s+"_GO_background"),GO_ATTRIBUTES):
                g,term,name,domain,code = rec.values()
                retrieved.add(g)
                if term and g in eligible:
                    if g in group:
                        full_go[g].add((term,name,domain,code))
                    if domain in DOMAINS and name:
                        terms[domain][term].add(g)
                        names[term] = name
                    else:
                        undefined.add((g,term))
            verified = all(full_go[g]==direct_go[g] for g in group if g in eligible)
            complete_go = verified and retrieved==mart_genes and bool(set(group)&eligible)
        else:
            retrieved,verified,complete_go = set(),False,False
        for domain in DOMAINS:
            term_genes = terms[domain]
            eligible_bg = set().union(*term_genes.values())
            state = "tested" if complete_go and eligible_bg and set(group)&eligible_bg else "BLOCKED"
            background.append(dict(species=s,analysis="GO",domain=domain,assembly=next(iter(group.values()))["assembly_version"],
                official_protein_coding=len(coding),biomart_protein_coding=len(mart_genes),matched_coding=len(eligible),
                returned_gene_records=len(retrieved),target_concordant=verified,effective_background=len(eligible_bg),
                target_n=len(group),effective_study=len(set(group)&eligible_bg),state=state,
                undefined_GO_gene_term_pairs=len(undefined),
                explanation=eligibility if state=="tested" else "缺少完整同版背景或有效研究对象"))
            sets = [("ALL",set(group))]
            if s=="Ta":
                sets += [(f,{g for g,r in group.items() if r["SDR_family"]==f}) for f in FAMILIES]
            for family,study in sets:
                ready = complete_go and bool(study&eligible_bg)
                cohort_audit.append(dict(species=s,analysis="GO",domain=domain,cohort=family,study_total=len(study),
                    study_effective=len(study&eligible_bg),background_effective=len(eligible_bg),state="tested" if ready else "BLOCKED",
                    reason="eligible" if ready else "empty effective study or incomplete matched background"))
                if ready:
                    enrich_go.extend(dict(r,cohort=family) for r in
                        enrichment(s,domain,term_genes,names,coding,study,eligible_bg,DATA_RELEASE))
        assembly = next(iter(group.values()))["assembly_version"]
        code,kegg_entry,kegg_assembly = KEGG_MATCHED.get(s,(NA,NA,NA))
        if s in KEGG_MATCHED and all(available(f"KEGG_{code}_{n}") for n in ("release","KO","pathway","pathway_names","Entrez")) and available(f"{s}_Entrez_background"):
            assert assembly.removeprefix("GCA_")==kegg_assembly.removeprefix("GCF_"),(s,assembly,kegg_assembly)
            kegg_source = f"KEGG {code} {kegg_entry} via NCBI GeneID"
            forward,reverse = defaultdict(set),defaultdict(set)
            entrez_genes = set()
            for r in mart_rows(path(f"{s}_Entrez_background"),("ensembl_gene_id","entrezgene_id")):
                g,gid = r.values()
                entrez_genes.add(g)
                if gid:
                    forward[g].add(gid)
                    reverse[gid].add(g)
            to_kegg,from_kegg = defaultdict(set),defaultdict(set)
            for kegg,gid in linked_pairs(path(f"KEGG_{code}_Entrez")):
                to_kegg[gid].add(kegg)
                from_kegg[kegg].add(gid)
            keymap = {}
            for g,gids in forward.items():
                if g in eligible and len(gids)==1:
                    gid = next(iter(gids))
                    kegg_ids = to_kegg[gid]
                    if len(reverse[gid])==1 and len(kegg_ids)==1:
                        kid = next(iter(kegg_ids))
                        if len(from_kegg[kid])==1:
                            keymap[g] = gid,kid
            back = {kid:g for g,(_,kid) in keymap.items()}
            assert len(back)==len(keymap)
            kp, pk, km = defaultdict(set),defaultdict(set),defaultdict(set)
            for kid,val in linked_pairs(path(f"KEGG_{code}_KO")):
                if kid in back:
                    km[kid].add(val)
            for kid,val in linked_pairs(path(f"KEGG_{code}_pathway")):
                if kid in back:
                    kp[kid].add(val)
                    pk[val].add(back[kid])
            pn = dict(linked_pairs(path(f"KEGG_{code}_pathway_names")))
            assert pk.keys()<=pn.keys()
            kbg = set().union(*pk.values())
            usable = entrez_genes==mart_genes and bool(kbg and set(group)&kbg)
            mapping = []
            for g,record in group.items():
                ids = keymap.get(g)
                state = ("unique_Ensembl_NCBI_KEGG_xref" if ids else "missing_NCBI_xref" if not forward[g] else
                         "nonunique_or_no_current_organism_xref")
                gid,kid = ids or (NA,NA)
                mapping.append({KEY:record[KEY],"gene_id":g,"NCBI_GeneID":gid,"KEGG_gene_id":kid,
                                "mapping_state":state,"original_BioMart_GeneIDs":pack(forward[g]),
                                "KO_n":len(km[kid]),"pathway_n":len(kp[kid])})
                for typ,entries in (("KO",km[kid]),("pathway",kp[kid])):
                    for term in sorted(entries):
                        name = pn[term].rsplit(" - ",1)[0] if typ=="pathway" else NA
                        ko.append(dict(mapping[-1],annotation_type=typ,annotation_id=term,annotation_name=name,
                             protein_id=record["evidence_protein_id"],family=record["SDR_family"],
                             assembly=record["assembly_version"],organism=code,source=kegg_source,
                             retrieval_date="2026-12-10",evidence_type="cross_database_inferred_association"))
                        keyed_annotations[g].append((term,name,"cross_database_inferred_association",kegg_source,state))
            table(f"{s.lower()}_kegg_crosswalk_audit",mapping)
            table(f"{s.lower()}_kegg_eligible_background",[dict(gene_id=g,NCBI_GeneID=gid,KEGG_gene_id=kid,
                          pathway_annotation=bool(kp[kid]),KO_annotation=bool(km[kid])) for g,(gid,kid) in sorted(keymap.items())],
                          ("gene_id","NCBI_GeneID","KEGG_gene_id","pathway_annotation","KO_annotation"))
            background.append(dict(species=s,analysis="KEGG",domain="pathway",assembly=next(iter(group.values()))["assembly_version"],
                official_protein_coding=len(coding),biomart_protein_coding=len(mart_genes),matched_coding=len(back),
                returned_gene_records=len(entrez_genes),target_concordant=entrez_genes==mart_genes,
                effective_background=len(kbg),target_n=len(group),effective_study=len(set(group)&kbg),
                state="tested" if usable else "BLOCKED",undefined_GO_gene_term_pairs=NA,
                explanation="unique Ensembl 63 coding to KEGG NCBI GeneID, pathway-annotated subset"))
            for f in TESTS if s=="Ta" else ("ALL",):
                study = {g for g,r in group.items() if f in ("ALL",r["SDR_family"])}
                ready = usable and bool(study&kbg)
                cohort_audit.append(dict(species=s,analysis="KEGG",domain="pathway",cohort=f,study_total=len(study),
                    study_effective=len(study&kbg),background_effective=len(kbg),state="tested" if ready else "BLOCKED",
                    reason="eligible" if ready else "empty effective study or incomplete matched background"))
                if ready:
                    enrich_ko.extend(dict(r,cohort=f) for r in
                        enrichment(s,"pathway",pk,pn,coding,study,kbg,kegg_source))
            kegg_audit.append(dict(species=s,study_assembly=assembly,organism=code,KEGG_assembly=kegg_assembly,
                valid_xrefs=len(back),state="tested" if usable else "BLOCKED",
                reason="unique ID and nonempty pathway denominator" if usable else "no qualified pathway-annotated study set",
                source_url=f"https://www.kegg.jp/entry/gn:{code}"))
        else:
            mapping = []
            code,other,reason = KEGG_MISMATCH.get(s,(code,kegg_assembly,"missing complete cross-reference receipt"))
            kegg_audit.append(dict(species=s,study_assembly=assembly,organism=code,KEGG_assembly=other,valid_xrefs=NA,
                state="BLOCKED",reason=reason,source_url=f"https://www.kegg.jp/entry/gn:{code}" if code!=NA else
                    "https://www.kegg.jp/brite/br08601.keg%2Btang"))
            background.append(dict(species=s,analysis="KEGG",domain="pathway",assembly=next(iter(group.values()))["assembly_version"],
                official_protein_coding=len(coding),biomart_protein_coding=len(mart_genes),matched_coding=NA,
                returned_gene_records=NA,target_concordant=NA,effective_background=NA,target_n=len(group),
                effective_study=NA,state="BLOCKED",undefined_GO_gene_term_pairs=NA,
                explanation="无本轮通过验收的同版唯一 KEGG 往返 ID 及背景"))
            cohort_audit.append(dict(species=s,analysis="KEGG",domain="pathway",cohort="ALL",study_total=len(group),
                study_effective=NA,background_effective=NA,state="BLOCKED",reason=reason))
        keyed_kegg = {r["gene_id"]:r for r in mapping}
        for g,r in group.items():
            key,e = r[KEY],motifs[r[KEY]]
            notes = gff_notes[key]
            if notes["description"]!=NA:
                keyed_annotations[g].append(("official_GFF_description",notes["description"],
                "source_description_prediction",notes["source_gff"],"exact_gene_id"))
            if e["ga_domains"]!=NA:
                for domain in e["ga_domains"].split(";"):
                    keyed_annotations[g].append((domain,"Pfam domain call","domain_architecture_inference",
                        e["historical_pfam_sources"],"frozen_E_exact_protein"))
            if g=="TraesCS5A03G1240000":
                keyed_annotations[g].append(("AMR68894.1","TaFAR4 primary-alcohol production in heterologous assays",
                    "external_construct_experimental_support","https://doi.org/10.1038/srep25008","exact_full_protein_sequence"))
            if not keyed_annotations[g]:
                keyed_annotations[g].append((NA,NA,"no_reliable_functional_annotation",NA,NA))
            for term,name,grade,origin,link in keyed_annotations[g]:
                annotation.append({KEY:key,"species":s,"gene_id":g,"evidence_protein_id":r["evidence_protein_id"],
                      "family":r["SDR_family"],"annotation_id":term,"description":name,"evidence_type":grade,
                      "source":origin,"annotation_release":r["annotation_version"],"mapping":link})
            coverage.append({KEY:key,"species":s,"gene_id":g,"family":r["SDR_family"],
                  "GO_status":"GO_annotation_present" if direct_go[g] else "no_reported_GO" if available(s+"_GO_target") else "BLOCKED",
                  "GO_n":len({x[0] for x in direct_go[g]}),"Pfam_GA_present":e["ga_domains"]!=NA,
                  "official_description_present":notes["description"]!=NA,
                  "KO_link_state":keyed_kegg.get(g,{}).get("mapping_state","BLOCKED"),
                  "KO_n":keyed_kegg.get(g,{}).get("KO_n",NA),"pathway_n":keyed_kegg.get(g,{}).get("pathway_n",NA)})
        print(s,"编码基因 GFF3 / BioMart / 交集",len(coding),len(mart_genes),len(eligible),
              "GO 研究座",sum(bool(direct_go[g]) for g in group),flush=True)
    table("GO_annotation",got)
    if ko:
        table("KO_annotation",ko)
    table("annotation_coverage",coverage)
    summary = []
    for s in DATASETS:
        for family in TESTS:
            group = [r for r in coverage if r["species"]==s and family in ("ALL",r["family"])]
            evaluated = any(r["KO_link_state"]!="BLOCKED" for r in group)
            summary.append(dict(species=s,family=family,loci=len(group),GO_loci=sum(r["GO_n"]>0 for r in group),
                 Pfam_GA_loci=sum(r["Pfam_GA_present"] for r in group),official_description_loci=sum(r["official_description_present"] for r in group),
                 KO_linked=sum(r["KO_n"] not in (NA,0) for r in group) if evaluated else NA,
                 pathway_linked=sum(r["pathway_n"] not in (NA,0) for r in group) if evaluated else NA,
                 KEGG_assessment="assessed" if evaluated else "not_available" if group else "not_applicable"))
    table("annotation_coverage_summary",summary)
    table("functional_annotation_evidence",annotation)
    table("enrichment_background_audit",background)
    table("enrichment_cohort_audit",cohort_audit)
    table("kegg_assembly_audit",kegg_audit)
    if enrich_go:
        table("GO_enrichment_results",enrich_go)
    if enrich_ko:
        table("KEGG_enrichment_results",enrich_ko)
    for label,results in (("GO",enrich_go),("KEGG",enrich_ko)):
        print(label,len(results),"项检验，校正后显著",sum(r["FDR_le_0_05"] for r in results),flush=True)


if __name__=="__main__":
    main()
