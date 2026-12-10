"""对三个已发表构建体做官方全蛋白组 BLASTP 对账。"""
import csv
import gzip
import re
import shutil
from subprocess import check_output, run

from Bio import SeqIO

from phase_common import ENTRY, ROOT, SENS, OUT, NA, KEY, sha_file, sha_text, table, rows, unique, rel

FIELDS = "qseqid sseqid pident length mismatch gapopen gaps qstart qend sstart send qlen slen evalue bitscore btop".split()
ASSAYS = dict(
    TaFAR2="Heterologous yeast; predominant C18:0 primary alcohol in reported assay.",
    TaFAR3="Heterologous yeast; predominant C28:0 primary alcohol in reported assay.",
    TaFAR4="INVSur4# yeast GC-MS; C22:0–C26:0 primary alcohols, predominantly C24:0 (83.2%); "
           "heterologous tomato fruit and Arabidopsis cer4 supports primary-alcohol production.")


def main():
    past = list(rows(ENTRY/"functional_reference_mapping.tsv"))
    official = ROOT/past[0]["official_proteome"]
    assert sha_file(official)==past[0]["official_proteome_sha256"]
    seqs = {}
    for r in past:
        record = SeqIO.read(ROOT/r["receipt"],"embl")
        found = [(f.qualifiers["protein_id"][0],f.qualifiers["translation"][0])
                 for f in record.features if f.type=="CDS" and "translation" in f.qualifiers]
        assert len(found)==1 and found[0][0]==r["protein_accession"]
        seq = found[0][1]
        assert len(seq)==int(r["protein_aa"]) and sha_text(seq.encode("ascii"))==r["protein_sha256"]
        seqs[r["functional_name"]] = seq
    query = OUT/"FAR_constructs.faa"
    query.write_text("".join(f">{name}\n{seq}\n" for name,seq in seqs.items()),encoding="ascii")
    work = OUT/"cache"
    work.mkdir(exist_ok=True)
    subject = work/"Ta_official_proteome.faa"
    if not subject.exists():
        with gzip.open(official,"rb") as src,subject.open("wb") as dst:
            shutil.copyfileobj(src,dst)
    blast_dir = ROOT/".venv/phase02/blast"
    blast = next(blast_dir.glob("*/bin/blastp.exe"))
    raw = OUT/"functional_reference_blastp.tsv"
    args = [str(blast),"-query",str(query),"-subject",str(subject),"-max_target_seqs","50","-max_hsps","1",
            "-evalue","1e-10","-seg","yes","-outfmt","6 "+" ".join(FIELDS),"-out",str(raw)]
    with (OUT/"far_references.log").open("w",encoding="utf8") as log:
        print(check_output([str(blast),"-version"],encoding="utf8").strip(),file=log)
        print(" ".join(args),file=log,flush=True)
        run(args,check=True,stdout=log,stderr=log)
    models = unique((r for r in rows(SENS/"isoform_features.tsv") if r["species_id"]=="Ta"),lambda r:r["protein_fasta_id"])
    with raw.open(newline="",encoding="utf8") as fh:
        hits = list(csv.DictReader(fh,fieldnames=FIELDS,delimiter="\t"))
    requested = {r["sseqid"] for r in hits}
    target_peptides = {}
    with gzip.open(official,"rt",encoding="utf8") as src:
        for r in SeqIO.parse(src,"fasta"):
            if r.id in requested:
                target_peptides[r.id] = str(r.seq).rstrip("*")
    similarity = []
    summaries = []
    for r in past:
        name = r["functional_name"]
        ranked = sorted((h for h in hits if h["qseqid"]==name),key=lambda h:(-float(h["bitscore"]),h["sseqid"]))
        best = float(ranked[0]["bitscore"])
        distinct = set()
        for rank,h in enumerate(ranked,1):
            protein = h["sseqid"]
            model = models.get(protein,{})
            gene = model.get("gene_id",protein.split(".")[0])
            qcov = (int(h["qend"])-int(h["qstart"])+1)/int(h["qlen"])
            scov = (int(h["send"])-int(h["sstart"])+1)/int(h["slen"])
            full_identity = seqs[name]==target_peptides[protein]
            near = float(h["bitscore"])>=best*.95 and qcov>=.9 and scov>=.9
            if near:
                distinct.add(gene)
            chr_match = re.match(r"TraesCS([1-7][ABD]|U)03G",gene)
            similarity.append(dict(h,rank=rank,gene_id=gene,stable_locus_key=model.get(KEY,NA),
                    frozen_family=model.get("SDR_family",NA),
                    model_roles=";".join(role for role,flag in (("E","is_evidence"),("R","is_representative"),
                           ("T","is_tree_input")) if model.get(flag)=="True") or NA,
                    chromosome=model.get("chromosome",chr_match[1] if chr_match else NA),
                    subgenome=model.get("subgenome",chr_match[1][-1] if chr_match else NA),query_coverage=qcov,
                    subject_coverage=scov,internal_gap_columns=int(h["gaps"]),
                    query_unaligned_ends=f'{int(h["qstart"])-1};{int(h["qlen"])-int(h["qend"])}',
                    subject_unaligned_ends=f'{int(h["sstart"])-1};{int(h["slen"])-int(h["send"])}',
                    exact_full_sequence=full_identity,near_best=near))
        exact = [h for h in similarity if h["qseqid"]==name and h["exact_full_sequence"]]
        assert len(exact)==int(name=="TaFAR4"),name
        if exact:
            assert exact[0]["sseqid"]=="TraesCS5A03G1240000.1.CDS"
        summaries.append(dict(r,best_blastp_protein=ranked[0]["sseqid"],near_best_distinct_loci=len(distinct),
            link_status="exact_full_sequence_single_official_protein" if exact else "approximate_no_exact_link",
            assay_context=ASSAYS[name],publication="https://doi.org/10.1038/srep25008"))
    table("functional_reference_similarity",similarity)
    table("functional_reference_mapping",summaries)
    print("已发表 FAR 构建体完成官方全蛋白组对账。",flush=True)


if __name__=="__main__":
    main()
