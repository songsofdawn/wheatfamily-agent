"""Phase 03B-2 正式数据闭环与关键边界回归。"""
from collections import Counter, defaultdict
from hashlib import sha256 as digest
from pathlib import Path
import sys
import unittest

import yaml

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from stage import A1, B1, OUT, ROOT, RUN, NEW, SPECIES, COHORTS, RULES, catalog, fasta_records, indexed, read_json, sha256, tsv, verify_inputs
from evidence import ADMITTED, STATUSES, grouping, present, yes
from audit_members import negative_verdict
from benchmark_dedup import BENCH, compare_hits, partition_hits
from integrate import COMPARISON, DATASETS, INTEGRATION, AUDIT, subgenome


def rows(path):
    return list(tsv(path))


class RuleTests(unittest.TestCase):
    def test_one_unresolved_isoform_blocks_rejection(self):
        hit = dict(direct_candidate=True,positive_sdr_evidence=False,concordant_non_sdr=True)
        self.assertEqual(negative_verdict("ambiguous",[hit])[0],"rejected")
        self.assertEqual(negative_verdict("ambiguous",[hit,hit|dict(concordant_non_sdr=False)])[0],"ambiguous")
        self.assertEqual(negative_verdict("ambiguous",[hit,hit|dict(direct_candidate=False,positive_sdr_evidence=True)])[0],"ambiguous")
        self.assertEqual(negative_verdict("probable",[hit])[0],"probable")

    def test_evalue_only_drift_is_not_equal(self):
        fixture = dict(protein_id="p",query_id="q",qstart="1",qend="90",sstart="3",send="92",length="90",qlen="90",slen="95",
                       bitscore="120",pident="65",evalue="1e-12",passed="True")
        a=partition_hits([fixture],True)
        b=partition_hits([fixture | {"evalue":"9e-13"}],True)
        counts, changes = compare_hits("fixture","blast",a,b,True)
        self.assertEqual(counts["evalue_different"],1)
        self.assertEqual(changes[0]["difference"],"evalue")
        self.assertEqual(counts["score_or_threshold_different"],0)

    def test_unplaced_is_preserved(self):
        metadata={"Td":{"main_chromosomes":["1A","1B"]}}
        self.assertEqual(subgenome("Td","1A",metadata),"A")
        self.assertEqual(subgenome("Td","1D",metadata),"unplaced_or_uncertain")
        self.assertEqual(subgenome("Td","unknownA",metadata),"unplaced_or_uncertain")


class DeliveryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.genes=indexed(tsv(INTEGRATION/"Triticeae_SDR_gene_catalog.tsv"),"stable_locus_key")
        cls.iso=grouping(tsv(INTEGRATION/"Triticeae_SDR_isoform_evidence.tsv"),"stable_locus_key")
        cls.entries=catalog()
        cls.species=grouping(cls.genes.values(),"species_id")

    def test_official_proteome_coverage_and_search_parameters(self):
        coverage = indexed(tsv(OUT/"search_coverage.tsv"),"species")
        self.assertEqual(coverage.keys(),set(NEW))
        cfg=yaml.safe_load((OUT/"config/v03_execution_snapshot.yaml").read_bytes())
        prior=yaml.safe_load((B1/"config/v03_execution_snapshot.yaml").read_bytes())
        self.assertEqual(cfg["rule_values"],prior["rule_values"])
        self.assertEqual(cfg["rule_values"],RULES)
        self.assertEqual(cfg["versions_verified"]["blastp"],prior["versions"]["blastp"])
        for sid,row in coverage.items():
            path=RUN/sid
            observed={h[0] for h,_ in fasta_records(ROOT/self.entries[sid]["files"]["protein"])}
            self.assertEqual(int(row["official_proteins"]),len(observed))
            self.assertEqual(row["searched_proteins"],row["official_proteins"])
            self.assertEqual(row["unsearched"],"0")
            self.assertEqual(row["unparseable"],"0")
            receipt=read_json(path/"search_status.json")
            self.assertEqual(sha256(OUT/"config/v03_execution_snapshot.yaml"),receipt["snapshot_sha256"])
            for filename,expected in receipt["evidence_sha256"].items():
                self.assertEqual(sha256(path/filename),expected)
            for cohort in COHORTS:
                self.assertEqual({h[0] for h,_ in fasta_records(path/cohort/"proteome.fasta")},observed)
                self.assertEqual(sha256(path/cohort/"blast_queries.fasta"),sha256(OUT/"config"/f"{cohort}.fasta"))
                cmd=receipt["blast_commands"][cohort][1]
                self.assertEqual(int(cmd[cmd.index("-max_target_seqs")+1]),len(observed))
                self.assertEqual(float(cmd[cmd.index("-evalue")+1]),RULES["blast_reporting_evalue"])

    def test_exact_benchmark_can_restore_each_original_identity(self):
        mapping=grouping(tsv(BENCH/"sequence_to_gene_mapping.tsv"),"species")
        observed={h[0]:s for h,s in fasta_records(BENCH/"unique_proteins.fasta")}
        summary=indexed(tsv(BENCH/"dedup_equivalence_summary.tsv"),"species")
        for sid in ("Hv","Aet"):
            entries=indexed(mapping[sid],"protein_id")
            self.assertEqual(len(entries),int(summary[sid]["a_targets"]))
            expected={h[0]:s for h,s in fasta_records(ROOT/self.entries[sid]["files"]["protein"]) if h[0] in entries}
            self.assertEqual(expected.keys(),entries.keys())
            for pid,seq in expected.items():
                key=entries[pid]["sequence_id"]
                self.assertEqual(observed[key],seq)
                self.assertEqual(key.split("_")[-1],digest(seq).hexdigest())
            self.assertTrue(any(len({r["gene_id"] for r in group})>1 for group in grouping(entries.values(),"sequence_id").values()))
        stats=rows(BENCH/"dedup_gene_classification_comparison.tsv")
        for sid in summary:
            self.assertEqual(sum(r["candidate_agreement"]!="True" for r in stats if r["species"]==sid),
                             int(summary[sid]["candidate_set_differences"]))
            self.assertEqual(sum(r["classification_agreement"]!="True" for r in stats if r["species"]==sid),
                             int(summary[sid]["locus_classification_differences"]))
            self.assertGreater(int(summary[sid]["raw_differences"]),0)
        decision=read_json(BENCH/"production_decision.json")
        self.assertEqual(decision["production_mode"],"all_official_isoforms")
        self.assertEqual(decision["dedup_equivalence_status"],"FAILED_NATIVE_SEARCH_SPACE")

    def test_gene_and_isoform_links_resolve_to_phase01(self):
        self.assertEqual(set(self.species),set(SPECIES))
        self.assertEqual(self.genes.keys(),self.iso.keys())
        for key,group in self.iso.items():
            gene=self.genes[key]
            self.assertEqual(key,f"{gene['species_id']}|{gene['assembly_version']}|{gene['gene_id']}")
            self.assertEqual(len(group),int(gene["isoform_count"]))
            self.assertEqual(len({r["sequence_sha256"] for r in group}),int(gene["unique_protein_count"]))
            self.assertIn(gene["audited_identity_status"],STATUSES)
            self.assertEqual(sum(yes(r["is_SDR_evidence_protein"]) for r in group),1)
            self.assertLessEqual(sum(yes(r["rule_selected_representative"]) for r in group),1)
            families={r["SDR_family"] if present(r["SDR_family"]) else r["historical_family_group"] for r in group
                      if r["identity_status"] in ADMITTED}-{"NA"}
            if len(families)>1:
                self.assertEqual(gene["SDR_family"],"NA")
                self.assertTrue(yes(gene["isoform_conflict"]))
        for sid,genes in self.species.items():
            actual = {r["protein_id"]:(r["gene_id"],r["transcript_id"],r["cds_fasta_id"])
                      for g in genes for r in self.iso[g["stable_locus_key"]]}
            recovered = {r["protein_fasta_id"]:(r["gene_id"],r["transcript_id"],r["cds_fasta_id"])
                         for r in tsv(ROOT/f"database/genomes/{sid}/processed/gene_transcript_protein.tsv")
                         if r["protein_fasta_id"] in actual}
            self.assertEqual(recovered,actual)

    def test_negative_overlay_is_traceable(self):
        changes={(r["species"],r["gene_id"]):r for r in tsv(AUDIT/"classification_changes.tsv")}
        record={(r["species"],r["gene_id"]):r for r in tsv(AUDIT/"hard_negative_audit.tsv")}
        for gene in self.genes.values():
            k=(gene["species_id"],gene["gene_id"])
            changed=gene["original_identity_status"]!=gene["audited_identity_status"]
            self.assertEqual(changed,k in changes)
            if changed:
                r=changes[k]
                self.assertEqual(gene["audited_identity_status"],r["audited_status"])
                self.assertTrue((ROOT/r["source_file"]).is_file())
                self.assertEqual(r["sdr_supported_isoforms"],"0")
                self.assertEqual(r["direct_isoforms"],r["consistent_negative_direct_isoforms"])
        for r in tsv(A1/"hard_negative_audit.tsv"):
            self.assertEqual(record["Ta",r["gene_id"]]["audited_status"],r["audited_status"])
        self.assertEqual(sum(yes(r["historical_b1_concordant"]) for r in record.values() if r["species"] in ("Aet","Tdic","Hv")),28)

    def test_historical_isoform_cases_and_new_conflicts_retained(self):
        old = {(r["species"],r["gene_id"]) for r in tsv(AUDIT/"isoform_specific_member_audit.tsv") if yes(r["historical_03bt"])}
        conflicts = rows(AUDIT/"isoform_family_conflict_audit.tsv")
        self.assertEqual(len(old),72)
        self.assertEqual(len({(r["species"],r["gene_id"]) for r in conflicts if yes(r["historical_03bt"])}),7)
        proteins=indexed((r for v in self.iso.values() for r in v),"cross_species_sequence_id")
        for item in conflicts:
            sid=item["species"]
            assembly=self.entries[sid]["assembly_accession"]
            for side in ("left","right"):
                r=proteins[f"{sid}|{assembly}|{item[side+'_protein']}"]
                self.assertEqual(r["gene_id"],item["gene_id"])
                label=r["SDR_family"] if present(r["SDR_family"]) else r["historical_family_group"]
                self.assertEqual(label,item[side+"_family"])
            self.assertGreater(float(item["aligned_columns"]),0)

    def test_dataset_and_matrices_recalculate_from_loci(self):
        summary=indexed(tsv(COMPARISON/"species_SDR_summary.tsv"),"species")
        keys=lambda name:{r["stable_locus_key"] for r in tsv(DATASETS/f"{name}.tsv")}
        strict, provisional, unresolved=(keys(n) for n in ("strict_comparison_set","provisional_accepted_set","unresolved_candidate_set"))
        self.assertTrue(strict<=provisional<=self.genes.keys())
        self.assertTrue(unresolved<=self.genes.keys())
        matrices={kind: indexed(tsv(COMPARISON/f"family_{kind}_matrix.tsv"),"family") for kind in
                  ("high_confidence","provisional_accepted","bounded_comparison","ambiguous","strict_comparison")}
        for sid,genes in self.species.items():
            state=Counter(r["audited_identity_status"] for r in genes)
            self.assertEqual({k:state[k] for k in STATUSES},{k:int(summary[sid][k]) for k in STATUSES})
            counts=defaultdict(Counter)
            for r in genes:
                family=r["SDR_family"]
                key=r["stable_locus_key"]
                self.assertEqual(key in strict,yes(r["strict_comparison"]))
                self.assertEqual(key in provisional,r["audited_identity_status"] in ADMITTED)
                self.assertEqual(key in unresolved,yes(r["unresolved_dataset"]))
                competing=yes(r["family_competition"])
                if r["audited_identity_status"]=="ambiguous" or key in provisional and competing:
                    counts["ambiguous"].update(set(r["hypothesis_families"].split(";")))
                if key in provisional and not competing:
                    counts["provisional_accepted"][family]+=1
                    counts["bounded_comparison"][family]+=yes(r["bounded_comparison"])
                    counts["high_confidence"][family]+=(r["audited_identity_status"]=="high_confidence" and r["family_confidence"]=="formal_supported")
                    counts["strict_comparison"][family]+=key in strict
            for kind,matrix in matrices.items():
                self.assertEqual({f:int(r[sid]) for f,r in matrix.items()},{f:counts[kind][f] for f in matrix})
        outgroups=rows(INTEGRATION/"outgroup_benchmark_index.tsv")
        self.assertEqual({r["species_id"] for r in outgroups},{"At","Os"})
        self.assertFalse(set(summary) & {"At","Os"})

    def test_fasta_ids_and_sequences_have_original_mapping(self):
        manifest=read_json(DATASETS/"dataset_manifest.json")
        maps=grouping(tsv(INTEGRATION/"sequences/sequence_id_mapping.tsv"),"collection")
        for collection,r in manifest["sequence_collections"].items():
            path=ROOT/r["path"]
            self.assertEqual(sha256(path),r["sha256"])
            iso_map=indexed(maps[collection],"sequence_id")
            seqs={h[0]:seq for h,seq in fasta_records(path)}
            self.assertEqual(seqs.keys(),iso_map.keys())
            self.assertEqual(len(seqs),r["records"])
            for identifier,sequence in seqs.items():
                row=iso_map[identifier]
                self.assertEqual(digest(sequence).hexdigest(),row["sha256"])
                gene=self.genes[row["stable_locus_key"]]
                self.assertIn(row["protein_id"],{x["protein_id"] for x in self.iso[row["stable_locus_key"]]})
                self.assertEqual(row["gene_id"],gene["gene_id"])
                if collection in {"evidence","evidence_CDS"}:
                    self.assertTrue(yes(gene["evidence_fasta_eligible"]))
                    self.assertFalse(yes(gene["family_competition"]))
        for sid in SPECIES:
            source=defaultdict(dict)
            for entries in maps.values():
                for row in entries:
                    if row["species_id"]==sid:
                        identifier=row["cds_id"] if row["collection"]=="evidence_CDS" else row["protein_id"]
                        source[row["source_file"]][identifier]=row["sha256"]
            for file,expected in source.items():
                matched={h[0]:digest(sequence).hexdigest() for h,sequence in fasta_records(ROOT/file) if h[0] in expected}
                self.assertEqual(expected,matched)

    def test_historical_hashes(self):
        self.assertGreater(verify_inputs(),1000)


if __name__=="__main__":
    unittest.main()
