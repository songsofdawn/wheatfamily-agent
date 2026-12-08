"""运行 PyHMMER，保留原始命中表和精确得分。"""

import pyhmmer
from pyhmmer.easel import Alphabet, DigitalSequenceBlock, TextSequence
from pyhmmer.plan7 import HMMFile

from common import write_tsv


FIELDS = """protein_id model model_name sequence_evalue domain_evalue conditional_domain_evalue
sequence_bits domain_bits hmm_from hmm_to hmm_coverage protein_from protein_to env_from env_to
protein_length model_length passed""".split()


def digital(sequences):
    alphabet = Alphabet.amino()
    return DigitalSequenceBlock(alphabet, [
        TextSequence(name=name, sequence=seq).digitize(alphabet) for name, seq in sequences.items()
    ])


def load_models(paths):
    for path in paths:
        with HMMFile(path) as handle:
            yield from handle


def hit_rows(model, hits):
    for hit in hits.reported:
        for domain in hit.domains.reported:
            aln = domain.alignment
            yield dict(protein_id=hit.name, model=model.accession or model.name, model_name=model.name,
                       sequence_evalue=hit.evalue, domain_evalue=domain.i_evalue,
                       conditional_domain_evalue=domain.c_evalue, sequence_bits=hit.score, domain_bits=domain.score,
                       hmm_from=aln.hmm_from, hmm_to=aln.hmm_to,
                       hmm_coverage=(aln.hmm_to - aln.hmm_from + 1) / model.M,
                       protein_from=aln.target_from, protein_to=aln.target_to,
                       env_from=domain.env_from, env_to=domain.env_to,
                       protein_length=hit.length, model_length=model.M)


def run_hmm(models, targets, directory, label, threads, report_evalue, thresholds=None, gathering=False):
    models = list(models)
    rows = {}
    if not models:
        write_tsv(directory / f"{label}.tsv", FIELDS, ())
        return []
    modes = {"reported": dict(E=report_evalue, domE=report_evalue)}
    if gathering:
        modes["gathering"] = dict(bit_cutoffs="gathering")
    for mode, options in modes.items():
        raw_rows = []
        for model, hits in zip(models, pyhmmer.hmmsearch(models, targets, cpus=threads, **options), strict=True):
            for raw in hit_rows(model, hits):
                raw_rows.append(raw)
                key = tuple(raw[f] for f in ("protein_id", "model", "protein_from", "protein_to", "hmm_from", "hmm_to"))
                passed = mode == "gathering"
                if thresholds is not None:
                    minimum = thresholds.get(model.name)
                    passed = bool(minimum and raw["sequence_bits"] >= minimum[0] and raw["domain_bits"] >= minimum[1])
                # E-value 的有效域搜索空间依赖各次搜索的报告阈值，保留首次搜索的值。
                chosen = rows.get(key, raw)
                rows[key] = chosen | {"passed": passed or chosen.get("passed", False)}
        write_tsv(directory / f"{label}.{mode}.raw.tsv", FIELDS[:-1], raw_rows)
    values = list(rows.values())
    write_tsv(directory / f"{label}.tsv", FIELDS, values)
    return values
