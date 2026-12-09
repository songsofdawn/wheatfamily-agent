"""下载少量 UniProtKB 来源快照并核验完整序列。"""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from urllib.request import urlopen

from common import sha


def snapshots(dest, references):
    dest.mkdir(parents=True,exist_ok=True)
    def fetch(entry):
        accession, family, basis, source = entry
        url=f"https://rest.uniprot.org/uniprotkb/{accession}.json"
        path=dest/f"{accession}.json"
        if not path.exists():
            for attempt in range(3):
                try:
                    with urlopen(url,timeout=20) as response:
                        payload=response.read()
                    decoded=json.loads(payload)
                    if decoded["primaryAccession"]!=accession:
                        raise ValueError(accession)
                    temp=path.with_suffix(".tmp")
                    temp.write_bytes(payload)
                    temp.replace(path)
                    break
                except (OSError,ValueError,KeyError) as exc:
                    if attempt==2:
                        return dict(accession=accession,status="fetch_failed",error=str(exc),url=url),b""
        data=json.loads(path.read_bytes())
        seq=data["sequence"]["value"].encode()
        audits=data["entryAudit"]
        protein=data["proteinDescription"]
        recommended=(protein.get("recommendedName") or protein["submissionNames"][0])["fullName"]["value"]
        fragment=protein.get("flag","").lower().startswith("fragment")
        if len(seq)!=data["sequence"]["length"] or data["primaryAccession"]!=accession:
            raise ValueError(accession)
        meta=dict(accession=accession,family=family,status="fragment" if fragment else "verified",
                  species=data["organism"]["scientificName"], taxon_id=data["organism"]["taxonId"],
                  protein_name=recommended, database=data["entryType"],sequence_version=audits["sequenceVersion"],
                  entry_version=audits["entryVersion"],last_sequence_update=audits["lastSequenceUpdateDate"],
                  protein_existence=data["proteinExistence"],amino_acids=len(seq),
                  sequence_sha256=hashlib.sha256(seq).hexdigest(),source_sha256=sha(path),
                  evidence_basis=basis, evidence_url=source,url=url)
        return meta, seq
    with ThreadPoolExecutor(max_workers=6) as pool:
        return list(pool.map(fetch,references))
