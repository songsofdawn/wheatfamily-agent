"""官方 CDS 对账、蛋白引导回译及异构体共同区间。"""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import permutations
from subprocess import run
from textwrap import wrap

from Bio.Data import CodonTable
from Bio.Seq import Seq
from pilot_common import *

STANDARD = CodonTable.unambiguous_dna_by_id[1]
STOPS = set(STANDARD.stop_codons)
CODONS = STANDARD.forward_table


def fasta(path):
    return {h[0]:s.decode("ascii").upper() for h,s in fasta_records(path)}


def output_fasta(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text("".join(f">{k}\n"+"\n".join(wrap(v,78))+"\n" for k,v in data.items()),encoding="ascii")


def validated_cds(raw,protein):
    if len(raw)%3 or not set(raw)<={"A","C","G","T"}:
        raise ValueError("CDS 阅读框或碱基不合格")
    if raw[:3]!="ATG" or raw[-3:] not in STOPS:
        raise ValueError("CDS 起始或末端终止不合格")
    cds = raw[:-3]
    translated = str(Seq(cds).translate(table=1))
    if "*" in translated or translated!=protein:
        raise ValueError("CDS 内部终止或与官方蛋白不一致")
    return cds


def backtranslate(protein_alignment,cds):
    codons = [cds[i:i+3] for i in range(0,len(cds),3)]
    i = 0
    data = []
    for aa in protein_alignment:
        if aa=="-":
            data.append("---")
            continue
        if i>=len(codons) or CODONS.get(codons[i])!=aa:
            raise ValueError("回译密码子与氨基酸不匹配")
        data.append(codons[i])
        i += 1
    if i!=len(codons) or "".join(data).replace("-","")!=cds:
        raise ValueError("回译去缺口 CDS 未恢复输入")
    return data


def substitution_info(x,y):
    if x==y:
        return 0.0,0.0,False
    differences = [i for i in range(3) if x[i]!=y[i]]
    scores = []
    for path in permutations(differences):
        curr = x
        synonymous = 0
        for i in path:
            nxt = curr[:i]+y[i]+curr[i+1:]
            if nxt not in CODONS:
                break
            synonymous += CODONS[curr]==CODONS[nxt]
            curr = nxt
        if curr==y:
            scores.append(synonymous)
    if not scores:
        return 0.0,0.0,True
    s = sum(scores)/len(scores)
    return s,len(differences)-s,False


def compare_codons(cols):
    s,n,unknown = 0.,0.,0
    single_s,single_n,multi,nt = 0,0,0,0
    for x,y in cols:
        sn,nn,bad = substitution_info(x,y)
        s += sn
        n += nn
        unknown += bad
        d = sum(a!=b for a,b in zip(x,y,strict=True))
        nt += d
        multi += d>1
        single_s += d==1 and sn==1
        single_n += d==1 and nn==1
    return dict(observed_nt_differences=nt,observed_single_step_synonymous=single_s,
                observed_single_step_nonsynonymous=single_n,multihit_codons=multi,
                shortest_path_synonymous=round(s,8),shortest_path_nonsynonymous=round(n,8),no_viable_path_codons=unknown)


def input_intents(selected,loci,models):
    required,scenarios = {},{}
    for r in selected:
        ends = tuple(r[f"stable_locus_{s}"] for s in ("a","b"))
        pair = r["pair_id"]
        e = [(k,loci[k]["evidence_transcript_id"]) for k in ends]
        scenarios[pair] = dict(E=tuple(e))
        for m in e:
            required[m] = "E"
        for side,key in enumerate(ends):
            if loci[key]["gene_id"]=="TRITD7Av1G026230" and r["focal_id"]!=NA:
                alt = (key,"TRITD7Av1G026230.1")
                assert models[alt]["codon_eligible"]=="True"
                required[alt] = "T"
                scenarios[pair]["T"] = tuple(alt if i==side else m for i,m in enumerate(e))
    alternatives = []
    for r in selected:
        if r["focal_id"]!=NA:
            continue
        for side in ("a","b"):
            k = r[f"stable_locus_{side}"]
            loc = loci[k]
            alt = k,loc["representative_transcript_id"]
            old = k,loc["evidence_transcript_id"]
            if alt!=old and models[alt]["codon_eligible"]=="True":
                q = abs(int(models[alt]["protein_aa"])-int(models[old]["protein_aa"]))
                if q and models[alt]["official_protein_sha256"]!=models[old]["official_protein_sha256"]:
                    alternatives.append((q,r["pair_id"],side,alt))
    chosen_keys = set()
    for q,pair,side,alt in sorted(alternatives,key=lambda x:(-x[0],*x[1:])):
        if alt[0] in chosen_keys or "R" in scenarios[pair]:
            continue
        required[alt] = "R"
        scenarios[pair]["R"] = tuple(alt if i==("a","b").index(side) else m for i,m in enumerate(scenarios[pair]["E"]))
        chosen_keys.add(alt[0])
        if len(chosen_keys)==2:
            break
    return required,scenarios


def official_sequences(required,models):
    meta = {r["local_path"]:r for r in rows(GENOMES)}
    requests = defaultdict(set)
    for k in required:
        m = models[k]
        for path,identifier in (("source_cds","cds_fasta_id"),("source_protein","protein_fasta_id")):
            requests[m[path]].add(m[identifier])
    official = {}
    def fetch(item):
        p,ids = item
        receipt = meta[p]
        assert receipt["database_release"]=="63" and sha_file(ROOT/p)==receipt["local_sha256"]
        return p,unique(((str(h[0]),s.decode("ascii").upper()) for h,s in fasta_records(ROOT/p) if h[0] in ids),lambda r:r[0])
    with ThreadPoolExecutor(max_workers=4) as pool:
        for p,found in pool.map(fetch,requests.items()):
            assert set(found)==requests[p],(p,requests[p]-set(found))
            official[p] = {i:v for i,v in found.values()}
    return official


def map_sequences(required,models,loci):
    official = official_sequences(required,models)
    sequence_dir = B2/"integration/sequences"
    archive_cds = fasta(sequence_dir/"Triticeae_SDR_evidence_CDS.fasta")
    archive_pep = fasta(sequence_dir/"Triticeae_SDR_evidence_proteins.fasta")
    ekeys = {k for k,t in required if required[k,t]=="E"}
    map_index = unique((r for r in rows(sequence_dir/"sequence_id_mapping.tsv") if r[KEY] in ekeys
                         and r["collection"] in ("evidence","evidence_CDS")),lambda r:(r[KEY],r["collection"]))
    genome_meta = {r["local_path"]:r for r in rows(GENOMES)}
    sequences,receipts = {},[]
    for k,role in sorted(required.items()):
        locus,transcript = k
        m = models[k]
        a = loci[locus]
        c,p = (genome_meta[m[k2]] for k2 in ("source_cds","source_protein"))
        assert (c["assembly_accession"],c["annotation_version"],c["species_id"])==(
            p["assembly_accession"],p["annotation_version"],p["species_id"])==(
            a["assembly_version"],a["annotation_version"],a["species_id"])
        raw = official[m["source_cds"]][m["cds_fasta_id"]]
        protein_raw = official[m["source_protein"]][m["protein_fasta_id"]]
        protein = protein_raw.removesuffix("*")
        csha,p_sha = sha_text(raw.encode()),sha_text(protein.encode())
        assert (csha,p_sha)==(m["official_cds_sha256"],m["official_protein_sha256"]) and m["codon_eligible"]=="True",k
        archive_id,archive_protein_id,archive_state = NA,NA,"not_applicable_alternate"
        if role=="E":
            p_row,c_row = (map_index.get((locus,x)) for x in ("evidence","evidence_CDS"))
            assert m["cds_fasta_id"]==a["evidence_cds_id"] and m["protein_fasta_id"]==a["evidence_protein_id"],k
            archive_state = "absent_frozen_FASTA_verified_official"
            if p_row and c_row:
                archive_protein_id,archive_id = p_row["sequence_id"],c_row["sequence_id"]
                assert all((r["transcript_id"],r["protein_id"],r["cds_id"])==(transcript,m["protein_fasta_id"],m["cds_fasta_id"])
                           for r in (p_row,c_row)),k
                assert (p_sha,csha)==(p_row["sha256"],c_row["sha256"]),k
                assert (archive_pep[archive_protein_id],archive_cds[archive_id])==(protein,raw),k
                archive_state = "archive_and_official_exact"
            else:
                assert not p_row and not c_row,k
        processed = validated_cds(raw,protein)
        sequences[k] = (raw,processed,protein)
        receipts.append(dict(stable_locus_key=locus,role=role,species_id=a["species_id"],assembly_version=a["assembly_version"],
            annotation=a["annotation_version"],transcript_id=transcript,cds_id=m["cds_fasta_id"],protein_id=m["protein_fasta_id"],
            CDS_SHA256=csha,protein_SHA256=p_sha,processed_CDS_SHA256=sha_text(processed.encode()),
            official_source_CDS=m["source_cds"],official_source_protein=m["source_protein"],
            frozen_CDS_FASTA_id=archive_id,frozen_protein_FASTA_id=archive_protein_id,frozen_FASTA_state=archive_state,
            model_qc=m["model_qc"],cds_nt=len(raw),protein_aa=len(protein),start=raw[:3],terminal_stop=raw[-3:],
            terminal_stop_removed=True,official_protein_terminal_star_removed=protein_raw!=protein,
            internal_stops=0,ambiguous_codons=0,translation_exact=True))
    return sequences,receipts


def mafft(path,proteins):
    output_fasta(path/"proteins.fasta",proteins)
    args = [str(MAFFT),"--quiet","--globalpair","--maxiterate","1000","--thread","1","--out","protein_alignment.fasta","proteins.fasta"]
    with (path/"mafft.log").open("wb") as log:
        proc = run(args,cwd=path,stdout=log,stderr=log,timeout=120)
    dump(path/"mafft_command.json",dict(executable=rel(MAFFT),args=args[1:],exit_code=proc.returncode))
    proc.check_returncode()
    aligned = fasta(path/"protein_alignment.fasta")
    assert {k:v.replace("-","") for k,v in aligned.items()}==proteins,path
    return aligned


def positional(alignment):
    index = [0]*len(alignment)
    for col in zip(*alignment,strict=True):
        for j,aa in enumerate(col):
            index[j] += aa!="-"
        yield tuple(index[j] if aa!="-" else None for j,aa in enumerate(col))


def pair_result(path,aligned,cdss,selected_cols=None):
    codons = {k:backtranslate(aligned[k],cdss[k]) for k in ("A","B")}
    output_fasta(path/"codon_alignment_raw.fasta",{k:"".join(v) for k,v in codons.items()})
    kept = [i for i,(a,b) in enumerate(zip(*codons.values(),strict=True)) if a in CODONS and b in CODONS]
    if selected_cols is not None:
        assert set(selected_cols)<=set(kept)
        kept = selected_cols
    data = [(codons["A"][i],codons["B"][i]) for i in kept]
    clean = {k:"".join(codons[k][i] for i in kept) for k in ("A","B")}
    output_fasta(path/"codon_alignment_filtered.fasta",clean)
    n = len(kept)
    lengths = {k:len(cdss[k])//3 for k in ("A","B")}
    aln_n = len(codons["A"])
    qc = dict(alignment_aa_columns=aln_n,protein_A_aa=lengths["A"],protein_B_aa=lengths["B"],
              effective_codons=n,comparable_amino_acids=n,coverage_A=n/lengths["A"],coverage_B=n/lengths["B"],
              amino_acid_identity=sum(CODONS[a]==CODONS[b] for a,b in data)/n if n else NA,
              gap_fraction=sum(v.count("---") for v in codons.values())/(2*aln_n),
              removed_columns=aln_n-n,ambiguous_codons=0,internal_stops=0,frameshift=0,backtranslation_ok=True,
              identical_full_CDS=cdss["A"]==cdss["B"],identical_comparable_CDS=clean["A"]==clean["B"])
    qc.update(compare_codons(data))
    enough = min(qc["coverage_A"],qc["coverage_B"])
    qc["pair_codon_qc"] = "main_grid_pass" if n>=150 and enough>=.8 else "diagnostic_grid_only" if n>=100 and enough>=.7 else "below_grid"
    return qc


def scenario_inputs(path,seqs,ends):
    raw,cdss,pep = ({label:seqs[end][i] for label,end in zip(("A","B"),ends,strict=True)} for i in range(3))
    output_fasta(path/"official_full_CDS.fasta",raw)
    output_fasta(path/"processed_CDS.fasta",cdss)
    return cdss,pep


def common_region(base,variants,seqs,label):
    model_e,model_alt = variants["E"],variants[label]
    side = next(i for i,(a,b) in enumerate(zip(model_e,model_alt,strict=True)) if a!=b)
    other = 1-side
    ids = ("A","B")
    path = base/f"{label}_common_mapping"
    path.mkdir(exist_ok=True)
    triple = mafft(path,dict(partner=seqs[model_e[other]][2],evidence=seqs[model_e[side]][2],alternate=seqs[model_alt[side]][2]))
    maps = {}
    for model in ("E",label):
        aligned = fasta(base/model/"protein_alignment.fasta")
        maps[model] = {(p[other],p[side]):i for i,p in enumerate(positional([aligned["A"],aligned["B"]])) if None not in p}
    idx = {"E":[] , label:[]}
    coords = []
    for column,(p,e,a) in enumerate(positional([triple[k] for k in ("partner","evidence","alternate")]),1):
        c1,c2 = maps["E"].get((p,e)),maps[label].get((p,a))
        retained = None not in (p,e,a,c1,c2)
        coords.append(dict(three_way_alignment_column=column,partner_aa_position=p,evidence_aa_position=e,alternate_aa_position=a,
                           E_pair_alignment_column=c1+1 if c1 is not None else NA,
                           alternate_pair_alignment_column=c2+1 if c2 is not None else NA,retained=retained))
        if retained:
            idx["E"].append(c1)
            idx[label].append(c2)
    assert all(x==sorted(x) and len(set(x))==len(x) for x in idx.values())
    table(rel(path/"coordinate_map").removeprefix(rel(OUT)+"/"),coords)
    results = {}
    for model in ("E",label):
        original = base/model
        common = base/(model+"_common")
        cdss,pep = scenario_inputs(common,seqs,variants[model])
        aligned = fasta(original/"protein_alignment.fasta")
        output_fasta(common/"proteins.fasta",pep)
        output_fasta(common/"protein_alignment.fasta",aligned)
        results[model+"_common"] = pair_result(common,aligned,cdss,idx[model])
    return results


def align_pair(r,variants,seqs):
    base = OUT/"runs"/r["pair_id"]
    base.mkdir(exist_ok=True,parents=True)
    result = {}
    for label,ends in variants.items():
        path = base/label
        cdss,pep = scenario_inputs(path,seqs,ends)
        result[label] = pair_result(path,mafft(path,pep),cdss)
        dump(path/"model_receipt.json",dict(A=ends[0],B=ends[1]))
    for label in variants.keys()-{"E"}:
        result.update(common_region(base,variants,seqs,label))
    for case,q in result.items():
        roles = variants[case.split("_")[0]]
        q.update(pair_id=r["pair_id"],pair_key=r["pair_key"],scenario=case,family=r["family"],layer=r["layer"],
                 focal_id=r["focal_id"],selection_reasons=r["selection_reasons"],transcript_A=roles[0][1],
                 transcript_B=roles[1][1],run_dir=rel(base/case))
    return list(result.values())


def main():
    freeze = load_json(OUT/"selection_freeze.json")
    assert sha_file(OUT/"pilot_pair_selection.tsv")==freeze["selected_sha256"]
    assert sha_file(OUT/"pilot_selection_rules.md")==freeze["rules_sha256"]
    selected = get("pilot_pair_selection")
    assert len(selected)==len({r["pair_key"] for r in selected})==freeze["pair_count"]==24
    loci = unique(rows(SENS/"locus_features.tsv"),lambda r:r[KEY])
    models = unique(rows(SENS/"isoform_features.tsv"),lambda r:(r[KEY],r["transcript_id"]))
    required,scenarios = input_intents(selected,loci,models)
    sequences,audit = map_sequences(required,models,loci)
    table("sequence_mapping_audit",audit)
    dump(OUT/"sequence_scenario_manifest.json",scenarios)
    results = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = [(r,pool.submit(align_pair,r,scenarios[r["pair_id"]],sequences)) for r in selected]
        for r,job in jobs:
            try:
                results.extend(job.result())
            except (OSError,ValueError,AssertionError,RuntimeError) as exc:
                results.append(dict(pair_id=r["pair_id"],pair_key=r["pair_key"],scenario="alignment_failure",
                                    family=r["family"],pair_codon_qc="failed",error=str(exc)))
    table("codon_alignment_qc",results)
    table("codon_filter_sensitivity",[dict(pair_id=r["pair_id"], scenario=r["scenario"],family=r["family"],
        min_effective_codons=n,min_bidirectional_coverage=c,effective_codons=r.get("effective_codons",NA),
        passes=r.get("effective_codons",0)>=n and min(r.get("coverage_A",0),r.get("coverage_B",0))>=c)
        for r in results for n in GRID_CODONS for c in GRID_COVERAGE])
    print(f"完成 {len(audit)} 个实际模型对账，生成 {len(results)} 个比对场景。",flush=True)


if __name__=="__main__":
    main()
