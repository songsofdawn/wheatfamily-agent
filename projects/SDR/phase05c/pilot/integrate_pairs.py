"""重建座对登记与版本对账，冻结目的性先导样本。"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations

from Bio import Phylo
from pilot_common import *

TABLES = (PAIRS,"duplication_candidates.tsv","ABD_homeolog_pairs.tsv")
CHANGE = TREE/"candidate_pair_tree_changes.tsv"


def evidence_index(loci, by_short):
    result = []
    primary = {}
    for version,path in (("04D",POST),("04A",PRE)):
        for filename in TABLES:
            source = path/filename
            for i,r in enumerate(rows(source),2):
                if r["family"] not in FAMILIES or not all(r[f"gene_{x}"] in by_short for x in ("a","b")):
                    continue
                a,b = (by_short[r[f"gene_{x}"]] for x in ("a","b"))
                assert r["family"]==loci[a]["SDR_family"]==loci[b]["SDR_family"]
                key = pair_key(a,b)
                q = intact(loci[a]) and intact(loci[b])
                item = r | dict(pair_key=key,version=version,source_path=rel(source),source_line=i,
                               source_table=filename,stable_locus_a=a,stable_locus_b=b,both_models_qc=q)
                result.append(item)
                if filename==PAIRS:
                    k = version,r["cohort"],key
                    assert k not in primary,k
                    primary[k] = item
    handoff = list(rows(SENS/"phase05c_candidate_pair_evidence.tsv"))
    def audit_key(r,source):
        return (r["version"],r["cohort"],r[source],r["stable_locus_a"],r["stable_locus_b"],r["relationship"])
    assert Counter(audit_key(r,"pair_source") for r in handoff)==Counter(audit_key(r,"source_path") for r in result)
    return result,primary


def membership(loci):
    group_index = defaultdict(list)
    members = []
    for version,path in (("04D",POST),("04A",PRE)):
        for file,kind,columns in ((GROUPS,"orthology",("gene_id",)),(ABD,"Ta_ABD",("A","B","D"))):
            for r in rows(path/file):
                if r["family"] not in FAMILIES:
                    continue
                for column in columns:
                    species = r.get("species","Ta")
                    key = loci.get(f"{species}|{r[column]}")
                    if not key:
                        continue
                    group_index[version,r["cohort"],kind,key].append(r["group_id"])
                    members.append(dict(version=version,cohort=r["cohort"],family=r["family"],group_type=kind,
                                        group_id=r["group_id"],stable_locus_key=key,source=rel(path/file)))
    table("group_membership_evidence",members)
    return group_index


def normalized_tree_path(family):
    if family=="SDR368C":
        return SDR/"phase03c"/family/"strict/ml.treefile"
    return TREE/"runs"/family/"evidence/ml.treefile"


def comparison_tree(primary,short_to_stable,loci):
    """按 04A 双高支持分割与同谱系近邻规则，在 E 树逐对重查。"""
    changes = {}
    prior = defaultdict(dict)
    stage = "orthology_edge_sensitivity.tsv"
    for r in rows(TREE/stage):
        key = pair_key(short_to_stable[r["gene_a"]],short_to_stable[r["gene_b"]])
        prior[key][r["scenario"]] = r
    tip_data = list(rows(TREE/"tree_input_reconciliation.tsv"))
    for family in FAMILIES:
        path = normalized_tree_path(family)
        tips = {r[KEY]:r["tip_id"] for r in tip_data if r["family"]==family and r["role"]=="member"}
        tree = Phylo.read(path,"newick")
        depth = tree.depths()
        terminals = {n.name:n for n in tree.get_terminals()}
        ancestry = {key:[tree.root,*tree.get_path(terminals[tip])] for key,tip in tips.items()}
        by_lineage = defaultdict(list)
        relevant = [r for (v,c,_),r in primary.items() if (v,c,r["family"])==("04D","strict",family)]
        for r in relevant:
            for side in ("a","b"):
                by_lineage[r[f"lineage_{side}"]].append(r[f"stable_locus_{side}"])
        # 未出现在成对证据的严格叶也可在树中构成竞争对象。
        for r in rows(POST/GROUPS):
            if r["cohort"]=="strict" and r["family"]==family:
                by_lineage[r["lineage"]].append(short_to_stable[f"{r['species']}|{r['gene_id']}"])
        by_lineage = {k:set(v) for k,v in by_lineage.items()}
        reverse = {v:k for k,v in tips.items()}
        sides = []
        for node in tree.get_nonterminals():
            support = (node.name or "").split("/")
            if len(support)==2 and float(support[0])>=80 and float(support[1])>=95:
                side = {reverse[n.name] for n in node.get_terminals() if n.name in reverse}
                if len(side)>=2 and len(tips)-len(side)>=2:
                    sides.append(side)
        signatures = {key:sum(1<<i for i,side in enumerate(sides) if key in side) for key in tips}
        @lru_cache(None)
        def distance(a,b):
            last = tree.root
            for x,y in zip(ancestry[a],ancestry[b]):
                if x is not y:
                    break
                last = x
            return depth[ancestry[a][-1]]+depth[ancestry[b][-1]]-2*depth[last]
        for r in relevant:
            a,b,k = (r[x] for x in ("stable_locus_a","stable_locus_b","pair_key"))
            dist = distance(a,b)
            competitors = set()
            if r["lineage_a"]!=r["lineage_b"]:
                for x,y,line in ((a,b,r["lineage_b"]),(b,a,r["lineage_a"])):
                    separating = signatures[x]^signatures[y]
                    for z in by_lineage[line]-{x,y}:
                        if (distance(x,z)+1e-8<dist and separating & ~(signatures[x]^signatures[z])):
                            competitors.add(z)
            evidence_row = prior[k].get("evidence",prior[k].get("archive",{}))
            historical = prior[k].get("archive",{})
            if evidence_row:
                assert abs(float(evidence_row["patristic_distance"])-dist)<1e-6,k
            control = prior[k].get("control",historical)
            changes[k] = dict(E_tree_patristic=dist,E_tree_closer_supported_competitors=pack(competitors),
                E_tree_direct=evidence_row.get("direct_two_tip_split",NA),E_tree_joint=evidence_row.get("direct_joint_support",NA),
                E_tree_sh=evidence_row.get("sh_alrt",NA),E_tree_uf=evidence_row.get("ufboot",NA),
                archive_tree_direct=historical.get("direct_two_tip_split",NA),archive_tree_joint=historical.get("direct_joint_support",NA),
                control_tree_direct=control.get("direct_two_tip_split",NA),control_tree_joint=control.get("direct_joint_support",NA),
                control_tree_patristic=control.get("patristic_distance",NA),
                E_tree_source=rel(path))
    return changes


def model_fields(a,b):
    fields = ("species_id","assembly_version","annotation_version","gene_id","chromosome","subgenome",
              "evidence_protein_id","evidence_transcript_id","evidence_cds_id","evidence_sequence_sha256",
              "evidence_cds_sha256","evidence_protein_aa","representative_transcript_id","representative_protein_id",
              "representative_sequence_sha256","tree_protein_id","tree_transcript_id","tree_sequence_sha256",
              "codon_analysis_eligible")
    return {f"{field}_{side}":r.get(field,NA) for side,r in (("a",a),("b",b)) for field in fields}


def build_registry(records,primary,loci,groups,tree_index,changed):
    by_pair = defaultdict(list)
    for r in records:
        by_pair[r["pair_key"]].append(r)
    tables,versions = [],[]
    for n,(k,source) in enumerate(sorted(by_pair.items()),1):
        left,right = k.split(" <> ")
        a,b = loci[left],loci[right]
        by_version = {(v,c):primary.get((v,c,k),{}) for v in ("04A","04D") for c in ("strict","provisional")}
        main = by_version["04D","strict"] or by_version["04D","provisional"]
        old = by_version["04A","strict"]
        strict = bool(by_version["04D","strict"])
        relationship = main["relationship"]
        layer = ("A" if relationship in REL_A else "B" if relationship in REL_B else "C") if strict else "P_sensitivity"
        common_groups = {}
        for v,c in by_version:
            for kind in ("orthology","Ta_ABD"):
                value = set(groups[v,c,kind,left])&set(groups[v,c,kind,right])
                common_groups[f"{kind}_{v}_{c}"] = pack(value)
        pair = dict(pair_id=f"P{n:04d}",pair_key=k,stable_locus_a=left,stable_locus_b=right,family=main["family"],
                    layer=layer,strict_04D=strict,provisional_04D=bool(by_version["04D","provisional"]),
                    both_models_qc=intact(a) and intact(b),provisional_only_endpoint=a["in_P_only"]=="True" or b["in_P_only"]=="True",
                    relationship_04D=relationship,relationship_04A_strict=old.get("relationship",NA),
                    relationship_04A_provisional=by_version["04A","provisional"].get("relationship",NA),
                    relationship_04D_provisional=by_version["04D","provisional"]["relationship"],
                    n_source_records=len(source),sources=pack(r["source_path"] for r in source),
                    focal_id=FOCAL_PAIRS.get(frozenset((a["gene_id"],b["gene_id"])),NA),tree_27_flag=k in changed,
                    relationship_changed=bool(old and old["relationship"]!=relationship),
                    main_source=main["source_path"],main_source_line=main["source_line"])
        pair |= model_fields(a,b) | common_groups | tree_index.get(k,{})
        pair |= {f"history_{field}":main[field] for field in
                 ("bilateral_support","left_count","right_count","left_anchors","right_anchors","rank_distance",
                  "intergenic_distance_bp","protein_identity","protein_bidirectional_coverage","tree_status",
                  "tree_patristic_distance","tree_closer_supported_competitors","exclusive_dual_support_edges",
                  "orientation","relationship_context","gene_a","gene_b","lineage_a","lineage_b","protein_a","protein_b")}
        tables.append(pair)
        for cohort in ("strict","provisional"):
            ra,rd = (by_version[v,cohort] for v in ("04A","04D"))
            if ra or rd:
                status = ("classification_change" if ra["relationship"]!=rd["relationship"] else "shared_stable") if ra and rd else (
                    "04D_only" if rd else "04A_only")
                versions.append(dict(pair_id=pair["pair_id"],pair_key=k,cohort=cohort,status=status,
                                     relationship_04A=ra.get("relationship",NA),relationship_04D=rd.get("relationship",NA),
                                     source_04A_line=ra.get("source_line",NA),source_04D_line=rd.get("source_line",NA),
                                     both_models_qc=pair["both_models_qc"]))
    return tables,versions


def select(registry):
    strict = [r for r in registry if r["strict_04D"] and r["both_models_qc"]]
    chosen = {}
    def identity(row):
        return info_number(row["history_protein_identity"])
    def add(label,condition,n=1,pool=strict,rank=None):
        existing = [item for item in chosen.values() if condition(item)]
        for item in existing[:n]:
            item["reasons"].append(label)
        need = n-min(n,len(existing))
        suitable = sorted((r for r in pool if condition(r) and r["pair_key"] not in chosen),
                          key=rank or (lambda r:(-info_number(r["history_protein_bidirectional_coverage"]),
                                                -int(r["history_left_count"])-int(r["history_right_count"]),r["pair_key"])))
        assert len(suitable)>=need,label
        for r in suitable[:need]:
            chosen[r["pair_key"]] = r | dict(reasons=[label])
    add("SDR117E 四焦点历史关系",lambda r:r["focal_id"]!=NA,4)
    add("04A→04D 严格分类变更",lambda r:r["relationship_changed"],3)
    for family in FAMILIES:
        add(f"{family} 跨种双侧同源候选",lambda r:r["family"]==family and r["layer"]=="A"
            and r["history_bilateral_support"]=="True" and r["species_id_a"]!=r["species_id_b"])
    for subgenomes in ({"A","B"},{"A","D"},{"B","D"}):
        add("Ta 亚基因组 "+"".join(sorted(subgenomes)),lambda r:r["species_id_a"]==r["species_id_b"]=="Ta"
            and r["layer"]=="A" and {r["subgenome_a"],r["subgenome_b"]}==subgenomes
            and r["Ta_ABD_04D_strict"]!=NA)
    add("四倍体 A/B 候选",lambda r:r["species_id_a"]==r["species_id_b"] and r["species_id_a"] in ("Td","Tdic")
        and r["layer"]=="A" and {r["subgenome_a"],r["subgenome_b"]}=={"A","B"})
    for rel_type,label in (("tandem_paralog_candidate","串联"),("proximal_paralog_candidate","近端")):
        add(label+"候选",lambda r:r["relationship_04D"]==rel_type,2)
    add("05B-4 树敏感诊断边",lambda r:r["tree_27_flag"],2)
    add("合格暂定独有座",lambda r:r["provisional_only_endpoint"] and r["both_models_qc"]
        and r["relationship_04D"] in REL_A and r["history_bilateral_support"]=="True",pool=registry)
    add("官方 CDS 完全相同的高相似诊断",lambda r:r["evidence_cds_sha256_a"]==r["evidence_cds_sha256_b"])
    add("低相似深分化诊断",lambda r:r["layer"]=="C" and 0<identity(r)<=65,
        rank=lambda r:(identity(r),r["pair_key"]))
    add("补足严格同源候选并优先现代低分化",lambda r:r["layer"]=="A" and identity(r)>=98,
        24-len(chosen)+sum(r["layer"]=="A" and identity(r)>=98 for r in chosen.values()),
        rank=lambda r:(-identity(r),r["pair_key"]))
    assert len(chosen)==24,len(chosen)
    return chosen


def main():
    loci = unique(rows(SENS/"locus_features.tsv"),lambda r:r[KEY])
    cohort = unique(rows(SENS/"cohort_membership.tsv"),lambda r:r[KEY])
    models = unique((r for r in rows(SENS/"isoform_features.tsv") if r["is_evidence"]=="True"),lambda r:r[KEY])
    for key,r in loci.items():
        m = models[key]
        assert (r["evidence_protein_id"],r["evidence_transcript_id"],r["evidence_cds_id"])==(
            m["protein_fasta_id"],m["transcript_id"],m["cds_fasta_id"]),key
        r.update(in_P_only=cohort[key]["in_P_only"],evidence_cds_sha256=m["official_cds_sha256"])
    short_to_stable = {short(r):k for k,r in loci.items()}
    evidence,primary = evidence_index(loci,short_to_stable)
    groups = membership(short_to_stable)
    trees = comparison_tree(primary,short_to_stable,loci)
    changed = {pair_key(short_to_stable[r["gene_a"]],short_to_stable[r["gene_b"]]):r for r in rows(CHANGE)}
    registry,versions = build_registry(evidence,primary,loci,groups,trees,changed)
    selected = select(registry)
    ids = {r["pair_key"]:r["pair_id"] for r in registry}
    table("pair_source_evidence",[r | dict(pair_id=ids[r["pair_key"]]) for r in evidence])
    table("version_reconciliation",versions)
    table("pair_relationship_summary",[dict(version=v,cohort=c,family=f,relationship=rel_type,pairs=n)
        for (v,c,f,rel_type),n in sorted(Counter((v,c,r["family"],r["relationship"]) for (v,c,k),r in primary.items()).items())])
    eligibility = []
    for r in registry:
        k = r["pair_key"]
        condition = ("model_QC_failed" if not r["both_models_qc"] else "provisional_sensitivity_only" if r["layer"]=="P_sensitivity"
                     else "relationship_review_only" if r["layer"]=="C" else "duplication_candidate_separate"
                     if r["layer"]=="B" else "E_tree_competitor_review" if r["E_tree_closer_supported_competitors"]!=NA
                     else "group_or_bilateral_evidence_review" if r["orthology_04D_strict"]==NA or r["history_bilateral_support"]!="True"
                     else "homology_candidate_pair_QC_pending")
        r.update(in_pilot=k in selected,pair_eligibility=condition)
        eligibility.append({x:r[x] for x in ("pair_id","pair_key","layer","relationship_04D","strict_04D","tree_27_flag",
                            "both_models_qc","in_pilot","pair_eligibility")} | dict(E_tree_closer_supported_competitors=
                            r.get("E_tree_closer_supported_competitors",NA),pair_codon_qc="pending" if k in selected else "not_run"))
    table("normalized_pair_registry",registry)
    table("pair_eligibility",eligibility)
    table("tree_sensitive_pair_audit",[r | {f"change_05B_{k}":v for k,v in changed[r["pair_key"]].items()}
                                     for r in registry if r["tree_27_flag"]])
    selection = []
    for i,(k,r) in enumerate(selected.items(),1):
        selection.append({key:value for key,value in r.items() if key!="reasons"} | dict(selection_order=i,selection_reasons=pack(r["reasons"])))
    table("pilot_pair_selection",selection)
    dump(OUT/"selection_freeze.json",dict(pair_count=len(selection),
         selected_sha256=sha_file(OUT/"pilot_pair_selection.tsv"),rules_sha256=sha_file(OUT/"pilot_selection_rules.md"),
         basis="历史关系、蛋白相似度、官方指纹和同源组，先于密码子比对及速率估算"))
    print(f"配对源记录 {len(evidence)}、唯一座对 {len(registry)}、双方模型 QC {sum(r['both_models_qc'] for r in registry)}，先导 {len(selection)}。")


if __name__=="__main__":
    main()
