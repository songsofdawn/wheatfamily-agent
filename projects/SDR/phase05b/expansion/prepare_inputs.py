"""材料预检、流式提取与按材料续跑。"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import json
import os
from time import perf_counter

import psutil

from adapters import ingest
from shared import (BASE, CACHE, ISO, NA, OUT, ROOT, SPECIES, archive_receipt, configurations,
                    dump, freeze, rel, rows, sha_file, source_receipt, write_table)


def extract(species, config, sources, frozen, isoforms, archive):
    started = perf_counter()
    receipt = source_receipt(species,config,sources,frozen)
    source_key = {r["path"]:r["sha256"] for r in receipt + archive}
    source_key.update({rel(OUT/name):sha_file(OUT/name) for name in ("shared.py","adapters.py","prepare_inputs.py")})
    target = CACHE/f"{species}.json"
    token = CACHE/f"{species}.receipt.json"
    if target.exists() and token.exists():
        prior = json.loads(token.read_text(encoding="utf8"))
        if prior["inputs"] == source_key and prior["payload_sha256"] == sha_file(target):
            return receipt, dict(prior["diagnostics"], cache="reused", current_seconds=round(perf_counter()-started,3))
    loci, children, windows, lengths, cds, pep, dup_cds, dup_pep, den, component, diagnostics = ingest(
        species,config,sources,frozen,isoforms)
    gene_ids = {g.key for entries in loci.values() for g in entries}
    tx_models = {gid:[f for f in children[gid] if f.kind.endswith("RNA") or f.kind in {"transcript","pseudogenic_transcript"}]
                 for gid in gene_ids}
    tx_ids = {tx.key for entries in tx_models.values() for tx in entries}
    kept_seqids = {f.seqid for entries in loci.values() for f in entries}
    payload = dict(loci={key:[asdict(g) for g in gs] for key,gs in loci.items()},
                   transcripts={key:[asdict(f) for f in models] for key,models in tx_models.items()},
                   children={key:[asdict(f) for f in children[key]] for key in tx_ids},
                   windows={key:seq.decode() for key,seq in windows.items()},
                   sequence_lengths={key:lengths[key] for key in kept_seqids},
                   component={key:component[key] for key in kept_seqids},
                   cds={key:seq.decode() for key,seq in cds.items()}, protein={key:seq.decode() for key,seq in pep.items()},
                   duplicate_cds=sorted(set(cds)&dup_cds),duplicate_protein=sorted(set(pep)&dup_pep),denominators=den, sources=sources)
    dump(target,payload)
    seconds = round(perf_counter()-started,3)
    mem = psutil.Process(os.getpid()).memory_info()
    diagnostics = dict(species_id=species, **diagnostics, strict_loci=len(frozen), input_status="PASS",
                       wall_seconds=seconds, peak_rss_bytes=getattr(mem,"peak_wset",NA),
                       genome_bp_per_second=round(sum(lengths.values())/seconds),
                       payload_sha256=sha_file(target), detail=NA)
    dump(token,dict(inputs=source_key,payload_sha256=diagnostics["payload_sha256"],diagnostics=diagnostics))
    return receipt,dict(diagnostics,cache="calculated",current_seconds=seconds)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=2)
    args = parser.parse_args()
    CACHE.mkdir(exist_ok=True)
    archive = archive_receipt()
    frozen = freeze()
    config = configurations()
    known = {r["stable_locus_key"] for r in frozen}
    evidence = [r for r in rows(ISO) if r["stable_locus_key"] in known]
    all_inputs, diagnostics = list(archive), []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = {s:pool.submit(extract,s,*config[s],[r for r in frozen if r["species_id"]==s],
                              [r for r in evidence if r["species_id"]==s],archive) for s in SPECIES}
        for s, job in jobs.items():
            try:
                receipt, result = job.result()
            except (ValueError, OSError, AssertionError) as error:
                receipt, result = [], dict(species_id=s,input_status="BLOCKED",detail=f"{type(error).__name__}: {error}")
            all_inputs.extend(receipt)
            diagnostics.append(result)
            print(f"{s} {result['input_status']} {result.get('wall_seconds',NA)} 秒 {result.get('detail',NA)}",flush=True)
    write_table("input_manifest.tsv",all_inputs)
    write_table("species_input_run.tsv",diagnostics)


if __name__ == "__main__":
    main()
