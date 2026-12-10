"""限定来源，提取 Kronos 补充表中的冻结 Svevo 转录本。"""
from collections import defaultdict
from statistics import mean, stdev

from openpyxl import load_workbook

from phase_common import ENTRY, OUT, PUBLIC, ROOT, FOCAL, KEY, NA
from phase_common import fetch, load, rel, rows, sha_file, strict_loci, table

CHEN = "https://doi.org/10.1186/s12870-023-04369-7"
XLSX = "https://static-content.springer.com/esm/art%3A10.1186%2Fs12870-023-04369-7/MediaObjects/12870_2023_4369_MOESM2_ESM.xlsx"
GUAN = "https://doi.org/10.3390/biology11020281"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE216253"


def main():
    path = fetch(XLSX,PUBLIC/"12870_2023_4369_MOESM2_ESM.xlsx",120)
    expected = {r["evidence_transcript_id"]:r for r in strict_loci().values() if r["species_id"]=="Td"}
    book = load_workbook(path,read_only=True,data_only=True)
    source = iter(book["Supplemental File 2"].values)
    assert "Svevo v1" in next(source)[0]
    stage_titles,replicates,samples = (next(source)[1:] for _ in range(3))
    sample_meta = []
    for stage,replicate,sample in zip(stage_titles,replicates,samples,strict=True):
        if stage:
            dpa = int(stage.split()[0])
        sample_meta.append(dict(sample_id=sample,days_post_anthesis=dpa,biological_replicate=replicate,
                         cultivar="Kronos",tissue="dissected endosperm",quantification="kallisto all-transcript TPM",
                         reference="Svevo v1",study="GSE216253",source=CHEN))
    assert [r["days_post_anthesis"] for r in sample_meta][::3]==[6,8,10,13,15,18,20,30]
    assert [r["biological_replicate"] for r in sample_meta]==[1,2,3]*8
    captured = {}
    for row in source:
        if row[0] in expected:
            assert row[0] not in captured
            captured[row[0]] = row[1:]
    book.close()
    seen, complete, profile, stats = [],[],[],[]
    for tx,locus in sorted(expected.items()):
        ident = {KEY:locus[KEY],"gene_id":locus["gene_id"],"family":locus["SDR_family"],"transcript_id":tx}
        values = captured.get(tx,(None,)*24)
        assert len(values)==24 and all(v is None or isinstance(v,(int,float)) and v>=0 for v in values)
        seen.append(dict(ident,matrix_row_exists=tx in captured,valid_samples=sum(v is not None for v in values),
                         state="exact_Svevo_v1_transcript_ID_Kronos_material" if tx in captured else "no_exact_matrix_row"))
        for sample,v in zip(sample_meta,values,strict=True):
            profile.append(dict(ident,**sample,TPM=NA if v is None else v,
                                state="missing" if v is None else "measured_zero" if v==0 else "observed_positive"))
        for i in range(0,24,3):
            vs = [v for v in values[i:i+3] if v is not None]
            stats.append(dict(ident,cultivar="Kronos",days_post_anthesis=sample_meta[i]["days_post_anthesis"],
                          n=len(vs),mean_TPM=mean(vs) if vs else NA,SD_TPM=stdev(vs) if len(vs)>1 else NA))
    table("kronos_sample_metadata",sample_meta)
    table("kronos_transcript_mapping",seen)
    table("kronos_transcript_TPM",profile)
    table("kronos_focal_expression",[r for r in stats if r["gene_id"] in FOCAL[2:]])
    audit = []
    for r in rows(ENTRY/"public_input_receipts.tsv"):
        audit.append(dict(resource=r["receipt"],material="Chinese Spring" if "embl" not in r["receipt"] else "published FAR construct",
             status="archived_"+r["status"],url=r["url"],path=r["receipt"],sha256=r["sha256"],
             limit="provider mean TPM and SD or archival metadata" if "embl" not in r["receipt"] else "published sequence"))
    runpath = ENTRY/"public_receipts/PRJNA780107_runs.tsv"
    runs = list(rows(runpath))
    table("PRJNA780107_study_runs",runs)
    audit.extend([
        dict(resource="PRJNA780107 independent grain quantification",material="Chinese Spring, whole grains, 0/2/4/6/8/10 DAP",
             status="BLOCKED_no_compatible_full_sample_matrix_found",url=GUAN,path=rel(runpath),sha256=sha_file(runpath),
             limit=f"{len(runs)} ENA runs; paper supplementary S2–S4/S6 and data availability checked; raw reads excluded"),
        dict(resource="PRJNA780107 supplementary information",material="Chinese Spring",status="audited",
             url="https://www.mdpi.com/article/10.3390/biology11020281/s1",path=NA,sha256=NA,
             limit="listed supplements supply run statistics, correlations, DEG sets and cluster assignments"),
        dict(resource="GSE216253 Supplementary File 2",material="Kronos dissected endosperm",
             status="retrieved_independent_cultivar",url=XLSX,path=rel(path),sha256=sha_file(path),
             limit=f"24 samples; Svevo v1 ID match {len(captured)}/{len(expected)} frozen E transcripts; explicitly Kronos"),
        dict(resource="GSE216253 study",material="Kronos",status="audited",url=GEO,path=NA,sha256=NA,
             limit="Chen and Watson-Lazowski et al. 2023; three independent plants per stage; 6–30 dpa"),
        dict(resource="Svevo biological material expression",material="Svevo",status="BLOCKED",
             url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE318338",path=NA,sha256=NA,
             limit="GSE318338 is Svevo Rel.2.0 with different coding IDs; no validated crosswalk to the project Svevo v1 focus or suitable matching direct matrix qualified"),
        dict(resource="Svevo Rel.2.0 reference and atlas",material="Svevo",status="audited_different_annotation",
             url="https://doi.org/10.1111/pbi.70673",path=NA,sha256=NA,
             limit="separate assembly and annotation with TrturSVE identifiers")
    ])
    checks = load("expression_id_mapping_audit")
    for r in checks:
        audit.append(dict(resource=r["gene_id"]+" reverse atlas alias",material="Chinese Spring",status=r["mapping_state"],
            url=r["reverse_url"],path=r["reverse_receipt"],sha256=r["reverse_sha256"],limit="source gene model metadata"))
    for prefix in ("official_crosswalk","legacy_proteome"):
        r = checks[0]
        receipt = r["official_crosswalk_file"] if prefix=="official_crosswalk" else r["legacy_proteome"]
        audit.append(dict(resource=prefix,material="Chinese Spring",status="retrieved",
                     url=r[prefix+"_url"],path=receipt,sha256=r[prefix+"_sha256"],
                     limit="gene-level correspondence or legacy protein comparison"))
    table("public_input_audit",audit)
    print(f"Kronos 24 个样本，匹配 {len(captured)}/{len(expected)} 个 Svevo 冻结 E 转录本。",flush=True)


if __name__=="__main__":
    main()
