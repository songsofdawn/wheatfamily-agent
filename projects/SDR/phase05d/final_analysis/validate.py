"""验收正式结果，覆盖链方向、离散点位概率和有效分母。"""
from collections import Counter, defaultdict
import csv
import gzip
from itertools import product
from math import isclose, log2
from statistics import mean, pstdev
from xml.etree.ElementTree import parse

import numpy as np
from Bio import SeqIO, motifs
from Bio.Seq import Seq
from PIL import Image

from annotate import hypergeom_tail_overrep,add_bh
from expression import ORDER,profile_stats
from phase_common import ARCH, BASELINE, ENTRY, FOCAL, FAR4, KEY, NA, OUT, ROOT
from phase_common import git, json_read, load, rel, rows, sha_file, sha_text, strict_loci, unique
from promoters import coordinates,trim
from scan_motifs import PFM, adjust_histogram, discrete_background


def validate_expression(loci):
    atlas = unique(load("expression_id_mapping_audit"),lambda r:r["gene_id"])
    expected = {r["gene_id"] for r in loci.values() if r["species_id"]=="Ta"}
    assert atlas.keys()==expected
    assert all(r["analysis_eligible"]==r["unique_in_95"]==r["official_snapshot_reciprocal"]==r["reverse_verified"]=="True"
               and r["legacy_isoforms_exact_to_E"]!=NA and sha_file(ROOT/r["reverse_receipt"])==r["reverse_sha256"]
               for r in atlas.values())
    long = unique(load("expression_long"),lambda r:(r["gene_id"],r["organ_stage"]))
    archived = unique(rows(ENTRY/"Ta_developmental_expression.tsv"),lambda r:(r["gene_id"],r["organ_stage"]))
    assert set(long)==set(archived)==set(product(expected,ORDER))
    assert all((r["mean_TPM"],r["provider_SD"])==(archived[k]["mean_TPM"],archived[k]["provider_SD"]) for k,r in long.items())
    assert Counter(r["state"] for r in long.values())==Counter(measured_zero=409,observed_positive=1016)
    wide = unique(load("expression_matrix"),lambda r:r["gene_id"])
    lg = unique(load("expression_matrix_log2"),lambda r:r["gene_id"])
    zs = unique(load("expression_matrix_z"),lambda r:r["gene_id"])
    n_ge1,zero = 0,0
    for g,rec in wide.items():
        vals = [float(rec[stage]) for stage in ORDER]
        logs = [float(lg[g][stage]) for stage in ORDER]
        n_ge1 += max(vals)>=1
        zero += max(vals)==0
        assert all(isclose(l,log2(v+1),abs_tol=1e-10) for l,v in zip(logs,vals,strict=True))
        if pstdev(logs):
            scores = [float(zs[g][stage]) for stage in ORDER]
            assert isclose(mean(scores),0,abs_tol=1e-10) and isclose(pstdev(scores),1,abs_tol=1e-10)
        else:
            assert all(zs[g][s]==NA for s in ORDER)
    assert (n_ge1,zero)==(85,1)
    tested = profile_stats(dict.fromkeys(ORDER,1)|{ORDER[0]:3,ORDER[-1]:3})
    assert (tested["peak_tied_stages"],tested["peak_tied_organs"])==(2,2)
    assert profile_stats(dict.fromkeys(ORDER,0))["tau_5_organs"]==NA
    assert profile_stats(dict.fromkeys(ORDER,None))["observed_points"]==0
    triads = load("homoeolog_group_audit")
    compare = load("homoeolog_expression_comparison")
    assert len(triads)==15 and len(compare)==len(triads)*len(ORDER)
    assert len([r for r in compare if r["eligibility"]=="descriptive"])==117
    assert all(isclose(sum(float(r[f"{s}_share"]) for s in "ABD"),1) for r in compare if r["eligibility"]=="descriptive")
    kronos = load("kronos_transcript_TPM")
    assert len(kronos)==61*24 and Counter(r["sample_id"] for r in kronos)==dict.fromkeys((f"S{i}_tpm" for i in range(1,25)),61)
    assert all(float(r["TPM"])==0 for r in kronos if r["gene_id"] in FOCAL[2:])


def validate_windows(loci):
    assert coordinates(50,"+",100,1000)==(1,49)
    assert coordinates(50,"-",100,1000)==(51,100)
    assert trim((1,49),50,"+",[(20,48,"neighbor")])==(49,49,["neighbor"])
    assert trim((51,100),50,"-",[(52,70,"neighbor")])==(51,51,["neighbor"])
    interval = unique(load("promoter_intervals"),lambda r:(r[KEY],int(r["window_bp"])))
    assert interval.keys()==set(product(loci,(1000,2000)))
    sequences = {}
    for w in (1000,2000):
        paths = [OUT/f"promoter_sequences_{w}bp{s}.fasta" for s in ("","_raw")]
        trimmed,raw = ({rec.id:str(rec.seq) for rec in SeqIO.parse(path,"fasta")} for path in paths)
        assert sum(int(r["acgt_bp"])>0 for (k,width),r in interval.items() if width==w)==311
        for k in loci:
            r = interval[k,w]
            s,t = trimmed.get(k,""),raw.get(k,"")
            assert len(t)==int(r["raw_bp"])<=w and len(s)==int(r["clipped_bp"])<=len(t)
            if t:
                assert sha_text(t.encode("ascii"))==r["raw_sha256"]
            if s:
                assert sha_text(s.encode("ascii"))==r["clipped_sha256"] and t.endswith(s)
                lo,hi,tss = (int(r[f]) for f in ("usable_start","usable_end","annotation_5prime"))
                assert (hi==tss-1 if r["strand"]=="+" else lo==tss+1)
                assert len(s)==hi-lo+1 and tss<=int(r["reference_seqid_bp"])
            sequences[k,w] = s
    return interval,sequences


def validate_motifs(interval,sequences):
    with PFM.open() as f:
        test = motifs.parse(f,"jaspar")[0]
    test.pseudocounts = .5
    scorer,p_tail = discrete_background(test.pssm)
    all_scores = Counter(sum(int(scorer[base][i]) for i,base in enumerate(site)) for site in product("ACGT",repeat=len(test)))
    assert all(isclose(p_tail[score],sum(n for v,n in all_scores.items() if v>=score)/4**len(test),abs_tol=1e-12)
               for score in all_scores)
    q,n = adjust_histogram(np.array([1.,.2,.01]),np.array([5,2,3]))
    assert n==10 and isclose(q[-1],.01*10/3)
    models = unique(load("motif_database_manifest"),lambda r:r["model_id"])
    assert len(models)==805
    total,retained,by_test = Counter(),Counter(),Counter()
    with gzip.open(OUT/"cis_element_occurrences.tsv.gz","rt",encoding="utf8",newline="") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            w = int(r["window_bp"])
            flank = interval[r[KEY],w]
            length = int(models[r["model_id"]]["width"])
            start = int(r["oriented_start_0based"])
            expected = sequences[r[KEY],w][start:start+length]
            assert len(expected)==length and not set(expected)-set("ACGT")
            assert r["match"]==(expected if r["relative_strand"]=="+" else str(Seq(expected).reverse_complement()))
            low,high = int(r["genomic_start_1based"]),int(r["genomic_end_1based"])
            assert high-low+1==length and int(flank["usable_start"])<=low<=high<=int(flank["usable_end"])
            tss = int(flank["annotation_5prime"])
            assert int(r["distal_offset_bp"])==(low-tss if flank["strand"]=="+" else tss-high)
            assert r["genomic_strand"]==("+" if r["relative_strand"]==flank["strand"] else "-")
            p,q = float(r["tail_p"]),float(r["bh_q"])
            assert 0<p<=1e-4 and p<=q<=1
            assert (q<=.05)==(r["q_le_0_05"]=="True")
            total[w] += 1
            retained[w] += q<=.05
            by_test[w,r["model_id"]] += 1
    assert sum(total.values())==200424 and retained=={2000:8247,1000:4489}
    multiplicity = unique(load("cis_element_multiplicity"),lambda r:(int(r["window_bp"]),r["model_id"]))
    bases_w = {w:sum(len(s) for (k,w_),s in sequences.items() if w_==w) for w in (1000,2000)}
    assert len(multiplicity)==2*len(models)
    assert all(by_test[k]==int(r["p_le_0_0001"])<=int(r["valid_tests"])<=2*bases_w[k[0]]
               for k,r in multiplicity.items())


def validate_function(loci):
    assert isclose(hypergeom_tail_overrep(5,2,2,1),.7)
    assert [x["BH_FDR"] for x in add_bh([dict(p_value=p) for p in (.01,.04,.02,1)])]==[.04,.04,.05333333333333334,1.0]
    cov = unique(load("annotation_coverage"),lambda r:r[KEY])
    assert cov.keys()==loci.keys()
    assert sum(int(r["GO_n"])>0 for r in cov.values())==283
    assert all(r["Pfam_GA_present"]=="True" for r in cov.values())
    assert sum(r["KO_n"] not in (NA,"0") for r in cov.values() if r["species"]=="Ta")==62
    assert sum(r["KO_n"] not in (NA,"0") for r in cov.values() if r["species"]=="Hv")==33
    report = unique(load("enrichment_cohort_audit"),lambda r:(r["species"],r["domain"],r["cohort"]))
    for file,expected_n,expected_fdr in (("GO_enrichment_results",38977,61),("KEGG_enrichment_results",655,18)):
        tests = load(file)
        assert len(tests)==expected_n and sum(r["FDR_le_0_05"]=="True" for r in tests)==expected_fdr
        by_group = defaultdict(list)
        for r in tests:
            n,N = int(r["study_effective"]),int(r["background_effective"])
            k,K = int(r["study_hits"]),int(r["background_hits"])
            key = (r["species"],r["domain"],r["cohort"])
            assert n==int(report[key]["study_effective"]) and N==int(report[key]["background_effective"])
            assert k<=min(n,K) and 0<K<=N and n<=N and report[key]["state"]=="tested"
            assert k==(0 if r["hit_gene_ids"]==NA else len(r["hit_gene_ids"].split(";")))
            by_group[key].append(r)
        for seq in by_group.values():
            assert sorted(seq,key=lambda r:float(r["p_value"]))==seq
            assert all(float(a["BH_FDR"])<=float(b["BH_FDR"]) for a,b in zip(seq,seq[1:]))
            # 每个检验族对最显著条目独立从支持集核对概率。
            r = seq[0]
            N,K,n,k = (int(r[x]) for x in ("background_effective","background_hits","study_effective","study_hits"))
            assert isclose(hypergeom_tail_overrep(N,K,n,k),float(r["p_value"]),rel_tol=1e-10)
    far = unique(load("functional_reference_mapping"),lambda r:r["functional_name"])
    assert far["TaFAR4"]["exact_official_proteins"]==FAR4+".1.CDS"
    assert all(far[f]["exact_official_proteins"]==NA for f in ("TaFAR2","TaFAR3"))
    raw_hits = [r for r in load("functional_reference_similarity") if r["exact_full_sequence"]=="True"]
    assert len(raw_hits)==1 and raw_hits[0]["model_roles"]=="E;R;T"


def validate_delivery():
    for figure in load("figure_index"):
        with Image.open(ROOT/figure["png"]) as im:
            assert min(im.info["dpi"])>=300 and im.width>1400 and im.height>800
        assert parse(ROOT/figure["svg"]).getroot().tag.endswith("}svg")
        assert all((ROOT/r).is_file() for r in figure["data"].split(";"))
    assert len(load("figure_index"))==8
    for claim in load("Manuscript_Claim_Evidence_Phase05D"):
        assert all((OUT/r).is_file() for r in claim["output"].split(";")),claim
    startup = json_read(OUT/"startup.json")
    assert startup["head"]==startup["remote"]==git("rev-parse","HEAD")==BASELINE
    assert startup["phase05c_reporting_correction"]["rate_qualified_clusters"]==31
    assert all(sha_file(ROOT/r["path"])==r["sha256"] for r in startup["checked"])
    assert not git("status","--porcelain","--untracked-files=no")
    assert all(p.startswith(rel(OUT)+"/") for p in git("ls-files","--others","--exclude-standard").splitlines())


if __name__=="__main__":
    frozen = strict_loci()
    validate_expression(frozen)
    print("表达及同源资格 PASS",flush=True)
    interval,seqs = validate_windows(frozen)
    validate_motifs(interval,seqs)
    print("上下游坐标、模型分布、全部基序回执 PASS",flush=True)
    validate_function(frozen)
    print("注释背景、富集及 FAR 对账 PASS",flush=True)
    validate_delivery()
    print("图表、陈述引用、Git 基准及历史保护 PASS",flush=True)
