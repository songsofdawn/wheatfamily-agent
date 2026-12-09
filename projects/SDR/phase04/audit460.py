"""逐座核对 SDR460A 严格门槛、家族模型、基因组背景和参考位点。"""
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from Bio import Phylo
from Bio.Align import PairwiseAligner
import pyhmmer

from common import AUDIT,B,C,OUT,SDR,emit,fasta,joined,key,members,put_fasta,sha,tsv
from references import snapshots

DEST=OUT/"04B"
REFS=(
    ("P52576","SDR460A","豌豆 IFR cDNA 克隆和功能研究","https://www.uniprot.org/uniprotkb/P52576/publications"),
    ("P52580","SDR460A","玉米 IFR-like 序列与表达研究","https://www.uniprot.org/uniprotkb/P52580/entry"),
    ("Q9LL41","SDR460A","松树 PCBER 功能分支对照，次级 accession O81651","https://pubmed.ncbi.nlm.nih.gov/10066819/"),
    ("Q9LD14","SDR460A","侧柏 PLR，功能分支对照","https://www.uniprot.org/uniprotkb/Q9LD14/entry"),
    ("Q8VYH7","SDR460A","水稻 IFR-like，跨物种支持","https://www.uniprot.org/uniprotkb/Q8VYH7/entry"),
)


def family_model():
    model = next(r for r in tsv(B/"config/hmm_model_policy.tsv") if r["model"]=="B32")
    path=Path(model["path"])
    if sha(path)!=model["sha256"]:
        raise RuntimeError("B32 SHA-256 与 Phase 03B2 不一致")
    return path,model


def add_references():
    path,model=family_model()
    training=dict(fasta(path.with_suffix(".fa")))
    alphabet=pyhmmer.easel.Alphabet.amino()
    records=snapshots(DEST/"references",REFS)
    new = [(meta["accession"],seq) for meta,seq in records if meta["status"]=="verified"]
    put_fasta(DEST/"supplemental_reference_proteins.fasta",new)
    with pyhmmer.plan7.HMMFile(path) as hmms:
        hmm=next(hmms)
    block=pyhmmer.easel.DigitalSequenceBlock(alphabet,[pyhmmer.easel.TextSequence(name=k.encode(),sequence=s.decode()).digitize(alphabet) for k,s in new])
    results={}
    for hits in pyhmmer.hmmsearch(hmm,block,cpus=2,E=10,domE=10):
        for hit in hits:
            dom=hit.best_domain
            a=dom.alignment
            name = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
            results[name]=dict(B32_sequence_bits=round(hit.score,3),
                                            B32_domain_bits=round(dom.score,3),
                                            B32_HMM_coverage=round((a.hmm_to-a.hmm_from+1)/hmm.M,4),
                                            archived_score_cutoffs_pass=(hit.score>=float(model["sequence_cutoff"])
                                                                         and dom.score>=float(model["domain_cutoff"])))
    aligner=PairwiseAligner(mode="global",match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-1)
    legacy_ids={r["reference_id"] for r in tsv(SDR/"phase02b/reference/sdr_reference_metadata.tsv")}
    rows = []
    for meta,seq in records:
        if meta["status"]!="verified":
            rows.append(meta)
            continue
        similarities=[]
        for k,s in training.items():
            c=aligner.align(seq.decode(),s.decode())[0].counts()
            similarities.append((c.identities/(c.identities+c.mismatches+c.gaps),k))
        identity, nearest=max(similarities)
        rows.append(meta|dict(nearest_B32_training=nearest, global_identity_to_training=round(identity,4),
                              identical_B32_training=identity==1.0,in_archived_phase02b_panel=meta["accession"] in legacy_ids,
                              role="supplemental_function_or_homology_reference")|results.get(meta["accession"],{}))
    emit(DEST/"supplemental_reference_audit.tsv",rows)


def model_hits(isoforms):
    best={}
    paths=defaultdict(set)
    for i in isoforms:
        for path in i["hmm_sources"].split(";"):
            if path not in ("NA","") and Path(path).exists():
                paths[Path(path)].add((i["species_id"],i["protein_id"]))
    for path, wanted in paths.items():
        pid_species={p:s for s,p in wanted}
        for r in tsv(path):
            p=r["protein_id"]
            if r["model"]!="B32" or p not in pid_species:
                continue
            k=pid_species[p],p
            if k not in best or float(r["domain_bits"])>float(best[k]["domain_bits"]):
                best[k]=r|{"path":path.as_posix()}
    return best


def aligned_columns(aligned, positions):
    mapping = [i for i,a in enumerate(aligned) if a!=45]
    return [mapping[p-1] for p in positions]


def run():
    DEST.mkdir(exist_ok=True)
    origin=C/AUDIT/"provisional"
    rich={key(r):r for r in members(AUDIT,"evidence_rich")}
    focal={key(r):r for r in members(AUDIT,"provisional")}
    evidence={f'{r["species_id"]}|{r["gene_id"]}':r for r in tsv(B/"datasets/dataset_membership_audit.tsv")
              if r["SDR_family"]==AUDIT}
    isoforms=[r for r in tsv(B/"integration/Triticeae_SDR_isoform_evidence.tsv")
              if f'{r["species_id"]}|{r["gene_id"]}' in focal]
    emit(DEST/"all_locus_isoform_evidence.tsv",isoforms)
    iso={(r["species_id"],r["protein_id"]):r for r in isoforms}
    hhit=model_hits(isoforms)
    qc={r["tip_id"]:r for r in tsv(origin/"sequence_QC.tsv")}
    alignment=dict(fasta(origin/"alignment.fasta"))
    refs={r["original_id"]:r["tip_id"] for r in tsv(origin/"members.tsv") if r["role"]=="reference"}
    anchor=alignment[refs["P52575"]]
    assert anchor.replace(b"-",b"")[143:144]==b"K"
    rossmann=aligned_columns(anchor,range(11,18))
    lys=aligned_columns(anchor,[144])[0]
    pats=defaultdict(list)
    for r in tsv(origin/"motif_occurrences.tsv"):
        pats[r["tip_id"]].append(r["pattern"])
    tree=Phylo.read(origin/"ml.treefile","newick")
    tips={r.name:r for r in tree.get_terminals()}
    branches=defaultdict(list)
    for r in tsv(origin/"branch_support.tsv"):
        if r["joint_support_80_95"]=="True":
            for side in ("side_a","side_b"):
                side_tips=r[side].split("|")
                for tip in side_tips:
                    branches[tip].append((len(side_tips),int(r["edge"]),r["sh_alrt"],r["ufboot"]))
    blocks=defaultdict(set)
    for r in tsv(OUT/"04A/seven_species_collinearity.tsv"):
        if r["family"]==AUDIT:
            for a,b in (("gene_a","gene_b"),("gene_b","gene_a")):
                blocks[r[a]].add(r[b])
    summaries=defaultdict(list)
    for k,r in sorted(focal.items()):
        audit=evidence[k]
        p=iso[r["species"],r["original_id"]]
        frozen_iso=iso[r["species"],audit["evidence_protein_id"]]
        tip=r["tip_id"]
        h=hhit.get((r["species"],r["original_id"]),{})
        branch=min(branches[tip],default=("NA","NA","NA","NA"))
        refdist, ref=min((tree.distance(tips[tip],tips[t]),name) for name,t in refs.items())
        rossman="".join(chr(alignment[tip][i]) for i in rossmann)
        row=dict(species=r["species"],gene_id=r["gene_id"],stable_locus_key=r["stable_locus_key"],
                 protein_id=r["original_id"],transcript_id=r["transcript_id"],cohort="evidence_rich" if k in rich else "other_17",
                 frozen_strict=audit["strict_comparison"],frozen_evidence_protein=audit["evidence_protein_id"],
                 frozen_strict_exclusion_reasons=audit["strict_exclusion_reasons"],
                 frozen_core_domain_passed=frozen_iso["core_domain_passed"],frozen_far_pair=frozen_iso["far_pair"],
                 protein_length=r["sequence_length"],identity=p["identity_status"],family_confidence=p["family_confidence"],
                 model_integrity=p["model_integrity"],model_flags=p["model_flags"],cds_integrity=p["cds_integrity"],
                 translation_status=p["translation_status"],pfam_evidence=p["pfam_evidence"],
                 competing_pfam=p["competing_pfam"],core_domain_passed=p["core_domain_passed"],far_pair=p["far_pair"],
                 B32_reported=h.get("path","NA"),B32_passed=h.get("passed","NA"),
                 B32_sequence_bits=h.get("sequence_bits","NA"),B32_domain_bits=h.get("domain_bits","NA"),
                 B32_model_coverage=h.get("hmm_coverage","NA"),B32_model_coordinates=joined(h.get(c,"NA") for c in ("hmm_from","hmm_to")),
                 HMM_evidence=p["hmm_evidence"],align_core_coverage=qc[tip]["core_coverage"],align_flags=qc[tip]["flags"],
                 P52575_Rossmann_window=rossman,P52575_G11_G14_G17_preserved=rossman[::3]=="GGG",
                 P52575_Lys144_residue=chr(alignment[tip][lys]),P52575_Lys144_alignment_column=lys+1,
                 YxxxK_like="catalytic_YxxxK_like" in pats[tip], tree_tip=tip,
                 evidence_rich_tree_tip=rich.get(k,{}).get("tip_id","NA"), nearest_archived_reference=ref,
                 nearest_archived_reference_distance=round(refdist,8), smallest_double_supported_side_size=branch[0],
                 smallest_double_supported_edge=branch[1],smallest_double_supported_SH=branch[2],
                 smallest_double_supported_UFBoot=branch[3],
                 bilateral_loci=joined(sorted(blocks[k])),bilateral_locus_count=len(blocks[k]),
                 cross_species_bilateral_loci=joined(sorted(b for b in blocks[k] if not b.startswith(r["species"]+"|"))))
        summaries[row["cohort"]].append(row)
    emit(DEST/"SDR460A_member_audit.tsv",[r for rows in summaries.values() for r in rows])
    stats=[]
    for cohort,rows in summaries.items():
        cover=[float(r["B32_model_coverage"]) for r in rows if r["B32_model_coverage"]!="NA"]
        stats.append(dict(cohort=cohort,n=len(rows),B32_known=len(cover),B32_pass=sum(r["B32_passed"]=="True" for r in rows),
                          median_B32_coverage=median(cover) if cover else "NA",
                          B32_coverage_at_least_0_80=sum(v>=.80 for v in cover),
                          alignment_warning=sum(r["align_flags"]!="NA" for r in rows),
                          Lys144_K=sum(r["P52575_Lys144_residue"]=="K" for r in rows),
                          Rossmann_GGG=sum(r["P52575_G11_G14_G17_preserved"] for r in rows),
                          YxxxK=sum(r["YxxxK_like"] for r in rows),
                          collinear=sum(r["bilateral_locus_count"]>0 for r in rows),
                          strict_reasons=joined(f"{k}={n}" for k,n in Counter(s for r in rows for s in r["frozen_strict_exclusion_reasons"].split(";")).items())))
    emit(DEST/"cohort_comparison.tsv",stats)
    add_references()


if __name__=="__main__":
    run()
