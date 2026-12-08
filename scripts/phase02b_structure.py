"""只使用已有的单蛋白公开结构，生成可复核的局部结构比较。"""

from concurrent.futures import ThreadPoolExecutor
import json
from urllib.request import Request, urlopen

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.Polypeptide import protein_letters_3to1

from common import atomic_bytes, write_tsv
from families.fetch_references import fetch_asset


PAIRS = (("A3C4S4", "2C54", "experimental_GME"),
         ("Q9SN86", "7MDH", "experimental_NADP_MDH"),
         ("Q9SN86", "2DFD", "published_NAD_MDH_structural_template"),
         ("Q9FX01", "Q67ZE1", "predicted_sterol_HSD_paralog"))


def coordinates(filename, accession):
    structures = MMCIFParser(QUIET=True).get_structure(accession, filename)
    chain = next(structures.get_chains())
    residues = [res for res in chain if "CA" in res and res.resname in protein_letters_3to1]
    return "".join(protein_letters_3to1[r.resname] for r in residues), [r["CA"] for r in residues]


def compare_structures(root, project):
    raw = project / "reference/raw"
    comparison = []
    sources = [fetch_asset(root, raw, "2DFD.cif", "https://files.rcsb.org/download/2DFD.cif")]
    accessions = {"Q9FX01", "Q67ZE1", "Q9SN86", "A3C4S4"}

    def fetch(accession):
        api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{accession}"
        receipt = fetch_asset(root, raw, f"AF_{accession}.txt", api_url)
        models = json.loads((root / receipt["path"]).read_bytes())
        meta = next(r for r in models if r["uniprotAccession"] == accession and not r["isComplex"])
        file = f"AF_{accession}_coordinates.cif"
        destination = raw / file
        if not destination.is_file():
            url = meta["cifUrl"]
            with urlopen(Request(url, headers={"User-Agent": "Mozilla/5.0"}), timeout=20) as response:
                payload = response.read()
            if not payload.startswith(b"data_AF-" + accession.encode()):
                raise ValueError(f"AlphaFold DB 坐标的登录号不符：{accession}")
            atomic_bytes(destination, payload)
        model = fetch_asset(root, raw, file, meta["cifUrl"])
        return accession, meta, raw / file, [receipt, model]

    with ThreadPoolExecutor(max_workers=4) as pool:
        data = {}
        tasks = {acc: pool.submit(fetch, acc) for acc in accessions}
        for accession, task in tasks.items():
            try:
                _, meta, path, receipts = task.result()
                data[accession] = (meta, path)
                sources.extend(receipts)
            except (OSError, ValueError, KeyError, StopIteration) as error:
                data[accession] = ({"error": " ".join(str(error).split())}, None)
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score, aligner.extend_gap_score = -10, -0.5
    for accession, partner, relation in PAIRS:
        a, af = data[accession]
        b, other = data.get(partner, ({}, raw / f"{partner}.cif"))
        if af is None or other is None or not other.is_file():
            comparison.append(dict(accession=accession, partner=partner, relation=relation,
                                   status="source_unavailable", note=a.get("error", b.get("error", "NA"))))
            continue
        sequence, atoms = coordinates(af, accession)
        second, second_atoms = coordinates(other, partner)
        aligned = aligner.align(sequence, second)[0]
        pairs = [(i, j) for i, j in zip(*aligned.indices, strict=True) if i >= 0 and j >= 0]
        kept = [(i, j) for i, j in pairs if atoms[i].bfactor >= 70 and
                (partner not in accessions or second_atoms[j].bfactor >= 70)]
        row = dict(accession=accession, partner=partner, relation=relation, model_version=a["latestVersion"],
                   partner_version=b.get("latestVersion", "PDB"), query_plddt_mean=a["globalMetricValue"],
                   sequence_aligned_pairs=len(pairs), aligned_sequence_identity=
                   sum(sequence[i] == second[j] for i, j in pairs) / len(pairs), high_confidence_ca_pairs=len(kept),
                   query_ca_fraction=len(kept) / len(sequence), partner_ca_fraction=len(kept) / len(second))
        if len(kept) >= 40:
            fit = Superimposer()
            fit.set_atoms([second_atoms[j] for i, j in kept], [atoms[i] for i, j in kept])
            row.update(status="compared", rmsd_angstrom=fit.rms,
                       note="同源比对的 Cα 叠合，未用于改变身份或证实催化活性")
        comparison.append(row)
    write_tsv(project / "benchmark/structure_comparison.tsv",
              """accession partner relation status model_version partner_version query_plddt_mean
              sequence_aligned_pairs aligned_sequence_identity high_confidence_ca_pairs query_ca_fraction
              partner_ca_fraction rmsd_angstrom note""".split(), comparison)
    write_tsv(project / "reference/structure_sources.tsv", "asset source status path bytes local_sha256 acquired_at".split(),
              sources)
    return comparison
