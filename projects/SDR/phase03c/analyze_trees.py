"""统计家族树、保守位点与不同数据口径下的成员和拓扑变化。"""
from collections import Counter, defaultdict
from itertools import combinations
import math
import re
from statistics import median

from Bio import Phylo, SeqIO
import numpy as np

from run_phylogeny import BOUNDARY, FAMILIES, OUT, SHARED, SPECIES
from phase23_shared import dump, emit, require, tsv, yes

AMINO=set("ACDEFGHIKLMNPQRSTVWY")
MOTIFS={"cofactor_like":r"TG...G.G","catalytic_YxxxK_like":r"Y...K"}
BRANCH_COLUMNS=["edge","side_a_size","side_b_size","sh_alrt","ufboot","joint_support_80_95","length","side_a","side_b"]


def parsed_model(directory):
    txt=(directory/"ml.iqtree").read_text(encoding="utf-8",errors="replace")
    found=re.search(r"Best-fit model according to BIC:\s*(\S+)",txt)
    if not found:
        found=re.search(r"Model of substitution:\s*(\S+)",txt)
    require(found is not None,f"无法读取 IQ-TREE 模型 {directory}")
    return found.group(1)


def support(node):
    label=node.name or ""
    fields=label.split("/")
    if len(fields)==2:
        return tuple(float(f) for f in fields)
    return (None,None)


def split_key(side,all_tips):
    a,b=tuple(sorted(side)),tuple(sorted(all_tips-side))
    return min((a,b),key=lambda val:(len(val),val))


def branches(tree,tip_mapping=None):
    tip_mapping=tip_mapping or {n.name:n.name for n in tree.get_terminals()}
    all_tips=set(tip_mapping.values())
    result={}
    for node in tree.get_nonterminals():
        side={tip_mapping[n.name] for n in node.get_terminals() if n.name in tip_mapping}
        if min(len(side),len(all_tips-side))<2:
            continue
        key=split_key(side,all_tips)
        val=support(node)
        if key not in result or (val[1] is not None and (result[key][1][1] is None or val[1]>result[key][1][1])):
            result[key]=(node,val)
    return result,all_tips


def topological_distance(left,right,lrows,rrows):
    lmap={r["tip_id"]:r["stable_locus_key"] for r in lrows if r["role"]=="member"}
    rmap={r["tip_id"]:r["stable_locus_key"] for r in rrows if r["role"]=="member"}
    common=set(lmap.values()) & set(rmap.values())
    triples=[(tree,{tip:key for tip,key in mapping.items() if key in common}) for tree,mapping in ((left,lmap),(right,rmap))]
    cuts=[branches(tree,mapping)[0] for tree,mapping in triples]
    strong=[{k for k,(_, (a,b)) in group.items() if a is not None and a>=80 and b>=95} for group in cuts]
    split_union=len(set(cuts[0])|set(cuts[1]))
    return dict(shared_loci=len(common),smaller_internal_splits=len(cuts[0]),larger_internal_splits=len(cuts[1]),
                shared_splits=len(set(cuts[0])&set(cuts[1])),rf_distance=len(set(cuts[0])^set(cuts[1])),
                split_jaccard=round(len(set(cuts[0])&set(cuts[1]))/split_union,6) if split_union else "NA",
                smaller_joint_supported=len(strong[0]),larger_joint_supported=len(strong[1]),
                jointly_supported_shared_splits=len(strong[0]&strong[1]))


def pair_dist(a,b):
    valid=[(x,y) for x,y in zip(a,b) if x in AMINO and y in AMINO]
    n=len(valid)
    return ((sum(x!=y for x,y in valid)/n) if n else None), n


def analyze_alignment(directory,rows,aligned):
    column_map=directory/"column_map.tsv"
    if column_map.exists():
        prior="strict" if directory.name=="strict_core" else "full"
        original={r.id:str(r.seq) for r in SeqIO.parse(directory.parent/prior/"alignment.fasta","fasta")}
        to_current={int(r["full_alignment_col"]):int(r["alignment_col"]) for r in tsv(column_map)}
    else:
        original=aligned
        to_current={i:i for i in range(1,len(next(iter(aligned.values())))+1)}
    seqs=[aligned[r["tip_id"]] for r in rows if r["role"]=="member"]
    array=np.array([list(s) for s in seqs])
    valid=np.isin(array,list(AMINO))
    columns=[]
    for index,col in enumerate(array.T,1):
        amino=Counter(x for x in col if x in AMINO)
        count=sum(amino.values())
        consensus,maxn=min(amino.items(),key=lambda item:(-item[1],item[0])) if count else ("NA",0)
        informative=count>=4 and sum(n>=2 for n in amino.values())>=2
        entropy=-sum((n/count)*math.log2(n/count) for n in amino.values()) if count else 0
        columns.append(dict(alignment_column=index,consensus=consensus,occupancy=round(count/len(seqs),6),
                            consensus_fraction=round(maxn/count,6) if count else "NA",
                            information_entropy=round(entropy,6),parsimony_informative=informative,
                            conserved=count>=0.8*len(seqs) and maxn>=0.9*count,
                            counts="|".join(f"{x}:{n}" for x,n in sorted(amino.items())) or "NA"))
    emit(directory/"alignment_columns.tsv",columns)
    core=[i for i,r in enumerate(columns) if r["occupancy"]>=0.8]
    length_median=median(int(r["sequence_length"]) for r in rows if r["role"]=="member")
    qc,motifs=[],[]
    for r in rows:
        seq=aligned[r["tip_id"]]
        full_seq=original[r["tip_id"]]
        coords=[i for i,x in enumerate(full_seq) if x!="-"]
        ungapped="".join(full_seq[i] for i in coords)
        for label,pattern in MOTIFS.items():
            for match in re.finditer(f"(?=({pattern}))",ungapped):
                start,end=match.start(1),match.end(1)
                mapped=[to_current.get(x+1) for x in coords[start:end]]
                entire=all(x is not None for x in mapped)
                motifs.append(dict(tip_id=r["tip_id"],original_id=r["original_id"],role=r["role"],pattern=label,
                    residue_string=match.group(1),protein_from=start+1,protein_to=end,
                    alignment_from=mapped[0] if entire else "NA",alignment_to=mapped[-1] if entire else "NA",
                    all_pattern_residues_in_alignment=entire))
        frac=sum(seq[i] in AMINO for i in core)/len(core) if core else 0
        flags=[]
        if not 0.7*length_median<=int(r["sequence_length"])<=1.3*length_median:
            flags.append("relative_length_outlier")
        if r["role"]=="member":
            if frac<0.8:
                flags.append("low_core_alignment_coverage")
            if any(x not in AMINO|{"-"} for x in seq):
                flags.append("uncertain_residues")
            model,_,structure=r["model_integrity"].partition("|")
            if model!="apparently_intact" or r["cds_integrity"]!="complete":
                flags.append("archived_model_caution")
            if structure in {"noncanonical_junction_requires_transcript_evidence","model_discrepancy_requires_review"}:
                flags.append("splice_model_caution")
        qc.append(dict(tip_id=r["tip_id"],species=r["species"],original_id=r["original_id"],role=r["role"],
                       input_length=r["sequence_length"],aligned_residues=len(seq.replace("-","")),core_coverage=round(frac,6),
                       flags="|".join(flags) or "NA"))
    emit(directory/"sequence_QC.tsv",qc)
    emit(directory/"motif_occurrences.tsv",motifs,
         ["tip_id","original_id","role","pattern","residue_string","protein_from","protein_to","alignment_from","alignment_to",
          "all_pattern_residues_in_alignment"])
    return dict(columns=len(columns),core_columns=len(core),conserved_columns=sum(r["conserved"] for r in columns),
                informative_columns=sum(r["parsimony_informative"] for r in columns),
                flagged_member_tips=sum(r["flags"]!="NA" and r["role"]=="member" for r in qc),
                flagged_anchor_tips=sum(r["flags"]!="NA" and r["role"]=="reference" for r in qc),
                **{f"{k}_member_tips":len({r["tip_id"] for r in motifs if r["pattern"]==k and r["role"]=="member"}) for k in MOTIFS})


def species_distances(directory,rows,aligned):
    distances=defaultdict(list)
    eligible=Counter()
    members=[r for r in rows if r["role"]=="member"]
    for a,b in combinations(members,2):
        if a["stable_locus_key"]==b["stable_locus_key"]:
            continue
        s1,s2=sorted((a["species"],b["species"]),key=SPECIES.index)
        eligible[s1,s2]+=1
        p,n=pair_dist(aligned[a["tip_id"]],aligned[b["tip_id"]])
        if n>=max(50,0.6*min(int(a["sequence_length"]),int(b["sequence_length"]))):
            distances[s1,s2].append((p,n))
    result=[]
    for i,s1 in enumerate(SPECIES):
        for s2 in SPECIES[i:]:
            values=distances[s1,s2]
            result.append(dict(species_1=s1,species_2=s2,eligible_pairs=eligible[s1,s2],comparable_pairs=len(values),
                median_pairwise_p_distance=round(median(x[0] for x in values),6) if values else "NA",
                q25=round(float(np.quantile([x[0] for x in values],0.25)),6) if values else "NA",
                q75=round(float(np.quantile([x[0] for x in values],0.75)),6) if values else "NA",
                median_joint_residues=median(x[1] for x in values) if values else "NA"))
    emit(directory/"species_pair_divergence.tsv",result)
    return result


def boundary_placement(directory,tree,rows,aligned,cuts,tips):
    anchor={family:defaultdict(list) for family in ("SDR7C","SDR73C")}
    for r in rows:
        if r["role"]=="reference":
            anchor[r["family"]][r["cluster"]].append(r["tip_id"])
    by_family={fam:{tip for group in clusters.values() for tip in group} for fam,clusters in anchor.items()}
    rows_by_tip={r["tip_id"]:r for r in rows}
    diagnostic=[]
    for key,(node,(a,b)) in cuts.items():
        side=set(key)
        for s in (side,tips-side):
            if by_family["SDR73C"]<=s and not (by_family["SDR7C"]&s):
                diagnostic.append(dict(split_anchor_families=True,sh_alrt=a if a is not None else "NA",
                    ufboot=b if b is not None else "NA",SDR73C_side_member_tips=len(s-by_family["SDR73C"]),
                    SDR73C_side_members="|".join(sorted(rows_by_tip[t]["original_id"] for t in s-by_family["SDR73C"]))))
                break
    emit(directory/"anchor_separating_splits.tsv",diagnostic,
         ["split_anchor_families","sh_alrt","ufboot","SDR73C_side_member_tips","SDR73C_side_members"])
    comparisons=[]
    terminal={n.name:n for n in tree.get_terminals()}
    for r in rows:
        if r["role"]!="member":
            continue
        tip=r["tip_id"]
        result={}
        for family,groups in anchor.items():
            candidates=[]
            for cluster,representatives in groups.items():
                vals=[(tree.distance(terminal[tip],terminal[other]),other) for other in representatives]
                distance,near=min(vals)
                candidates.append((distance,cluster,near))
            distance,cluster,near=min(candidates)
            p,n=pair_dist(aligned[tip],aligned[near])
            result.update({family+"_nearest_tree_distance":round(distance,7),family+"_nearest_reference":rows_by_tip[near]["original_id"],
                           family+"_nearest_cluster":cluster,family+"_joint_alignment_residues":n,
                           family+"_nearest_p_distance":round(p,6) if p is not None else "NA",
                           family+"_anchor_clusters":len(groups)})
        near_family="SDR73C" if result["SDR73C_nearest_tree_distance"]<result["SDR7C_nearest_tree_distance"] else (
            "SDR7C" if result["SDR73C_nearest_tree_distance"]>result["SDR7C_nearest_tree_distance"] else "tie")
        comparisons.append(dict(species=r["species"],gene_id=r["gene_id"],protein_id=r["original_id"],tip_id=tip,
                                nearest_anchor_label=near_family,interpretation="descriptive_not_family_assignment",**result))
    emit(directory/"boundary_placement.tsv",comparisons)
    pairs=(("AET1Gv20441900.1","AET1Gv20441900.2"),("AET1Gv20441900.4","AET1Gv20441900.2"),
           ("TuG1812G0100001929.01.T01","TuG1812G0100001929.01.T02"),
           ("TuG1812G0100001929.01.T03","TuG1812G0100001929.01.T02"))
    by_protein={r["original_id"]:r["tip_id"] for r in rows}
    paired=[]
    for long,short in pairs:
        i,j=by_protein[long],by_protein[short]
        p,n=pair_dist(aligned[i],aligned[j])
        paired.append(dict(long_protein=long,short_protein=short,shared_residues=n,
                           pairwise_p_distance=round(p,7),patristic_distance=round(tree.distance(terminal[i],terminal[j]),7)))
    emit(directory/"disputed_long_short_pairs.tsv",paired)
    return diagnostic,comparisons


def analyze(directory):
    if (directory/"status.json").is_file():
        return dict(status="not_estimable"),[],None
    rows=list(tsv(directory/"members.tsv"))
    aligned={r.id:str(r.seq) for r in SeqIO.parse(directory/"alignment.fasta","fasta")}
    tree=Phylo.read(directory/"ml.treefile","newick")
    require(set(aligned)=={r["tip_id"] for r in rows}=={n.name for n in tree.get_terminals()},f"树样本对账失败 {directory}")
    cuts,tips=branches(tree)
    stats=[]
    for count,(key,(node,(a,b))) in enumerate(sorted(cuts.items()),1):
        stats.append(dict(edge=count,side_a_size=len(key),side_b_size=len(tips)-len(key),
                          sh_alrt=a if a is not None else "NA",ufboot=b if b is not None else "NA",
                          joint_support_80_95=a is not None and a>=80 and b>=95,
                          length=node.branch_length,side_a="|".join(key),side_b="|".join(sorted(tips-set(key)))))
    emit(directory/"branch_support.tsv",stats,BRANCH_COLUMNS)
    members=[r for r in rows if r["role"]=="member"]
    by_species=Counter({sid:len({r["stable_locus_key"] for r in members if r["species"]==sid}) for sid in SPECIES})
    emit(directory/"species_member_counts.tsv",(dict(species=sid,loci=by_species[sid],tips=sum(r["species"]==sid for r in members))
                                                 for sid in SPECIES))
    pairs=species_distances(directory,rows,aligned)
    model=parsed_model(directory)
    log=(directory/"ml.log").read_text(encoding="utf-8",errors="replace")
    values=re.findall(r"Bootstrap correlation coefficient of split occurrence frequencies:\s*([\d.]+)",log)
    convergence=float(values[-1]) if values else "NA"
    out=dict(status="estimated",model=model,tips=len(rows),loci=sum(by_species.values()),anchor_tips=len(rows)-len(members),
             internal_splits=len(stats),joint_supported=sum(r["joint_support_80_95"] for r in stats),
             ufboot_correlation=convergence,ufboot_converged=convergence!="NA" and convergence>=0.99,
             missing_support=sum(r["ufboot"]=="NA" for r in stats),species_counts=dict(by_species),
             member_exact_sequence_groups=len({r["sequence_sha256"] for r in members}),
             median_interspecies_p_distance=median(r["median_pairwise_p_distance"] for r in pairs if
                r["species_1"]!=r["species_2"] and r["median_pairwise_p_distance"]!="NA"))
    out.update(analyze_alignment(directory,rows,aligned))
    if directory.parent.name==BOUNDARY:
        separators,placement=boundary_placement(directory,tree,rows,aligned,cuts,tips)
        out["anchor_separating_splits"]=len(separators)
        out["well_supported_anchor_separating_splits"]=sum(r["sh_alrt"]!="NA" and r["sh_alrt"]>=80 and r["ufboot"]>=95 for r in separators)
        out["nearest_SDR73C_tips"]=sum(r["nearest_anchor_label"]=="SDR73C" for r in placement)
        out["nearest_SDR7C_tips"]=sum(r["nearest_anchor_label"]=="SDR7C" for r in placement)
    dump(directory/"summary.json",out)
    return out,rows,tree


def main():
    all_results={}
    for fam in (*FAMILIES,BOUNDARY):
        scenarios=("full","shared_core","cluster_balanced","omit_shared_cluster") if fam==BOUNDARY else (
                   ("strict","evidence_rich","provisional") if fam=="SDR460A" else ("strict","provisional"))
        if fam=="SDR114C":
            scenarios+=("strict_core",)
        bundle={s:analyze(OUT/fam/s) for s in scenarios}
        record={s:bundle[s][0] for s in scenarios}
        if fam!=BOUNDARY:
            small="evidence_rich" if fam=="SDR460A" else "strict"
            _,lrows,left=bundle[small]
            _,rrows,right=bundle["provisional"]
            record["sensitivity"]=dict(basis=small,**topological_distance(left,right,lrows,rrows))
            same={r["stable_locus_key"]:r["original_id"] for r in lrows if r["role"]=="member"}
            record["sensitivity"]["shared_loci_with_isoform_change"]=sum(
                same.get(r["stable_locus_key"]) not in (None,r["original_id"]) for r in rrows if r["role"]=="member")
        if fam=="SDR114C":
            _,core_rows,core_tree=bundle["strict_core"]
            record["core_sensitivity"]=topological_distance(left,core_tree,lrows,core_rows)
        dump(OUT/fam/"family_summary.json",record)
        all_results[fam]=record
        print(f"统计完成 {fam}",flush=True)
    b=all_results[BOUNDARY]
    by_tip={}
    for scenario in b:
        for row in tsv(OUT/BOUNDARY/scenario/"boundary_placement.tsv"):
            key=row["species"],row["gene_id"],row["protein_id"]
            record=by_tip.setdefault(key,{k:row[k] for k in ("species","gene_id","protein_id")})
            record.update({scenario+"_"+field:row[field] for field in
                           ("nearest_anchor_label","SDR73C_nearest_reference","SDR7C_nearest_reference",
                            "SDR73C_joint_alignment_residues","SDR7C_joint_alignment_residues")})
    emit(OUT/BOUNDARY/"comparison_across_scenarios.tsv",by_tip.values())
    dump(OUT/"analysis_summary.json",all_results)


if __name__=="__main__":
    main()
