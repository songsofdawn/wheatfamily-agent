"""保存同版 BioMart 查询和有限的 KEGG 资源核查回执。"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import shutil
from time import sleep
from xml.etree.ElementTree import Element, SubElement, tostring
from urllib.parse import urlencode

from phase_common import PUBLIC, fetch, strict_loci, table, rel, sha_file, NA

MART = "https://jun2026-plants.ensembl.org/biomart/martservice"
DATASETS = dict(Ta="tarefseqv2_eg_gene",Td="tturgidum_eg_gene",Tdic="tdicoccoides_eg_gene",
                Tu="turartu_eg_gene",Aet="atauschii_eg_gene",Hv="hvulgare_eg_gene",Sc="scereale_eg_gene")
GO_ATTRIBUTES = ("ensembl_gene_id","go_id","name_1006","namespace_1003","go_linkage_type")
KEGG_MATCHED = {"Ta":("taes","T07757","GCF_018294505.1"),"Hv":("hvg","T11213","GCF_904849725.1")}


def mart_query(species,filters,attributes):
    query = Element("Query",dict(virtualSchemaName="plants_mart",formatter="TSV",header="0",
                                  uniqueRows="1",count="",datasetConfigVersion="0.6",completionStamp="1"))
    dataset = SubElement(query,"Dataset",dict(name=DATASETS[species],interface="default"))
    for name,value in filters.items():
        SubElement(dataset,"Filter",dict(name=name,value=value))
    for name in attributes:
        SubElement(dataset,"Attribute",dict(name=name))
    return MART+"?"+urlencode({"query":tostring(query,encoding="unicode")})


def mart_rows(path,columns):
    opener = gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",encoding="utf-8-sig",newline="") as f:
        for line in f:
            raw = line.rstrip("\r\n")
            if raw=="[success]":
                return
            fields = raw.split("\t")
            if len(fields)!=len(columns) or raw.startswith("Query ERROR"):
                raise ValueError(f"{path.name}: {raw[:350]}")
            yield dict(zip(columns,fields,strict=True))
    raise ValueError(f"{path.name} 缺少 BioMart completion stamp")


def download(job):
    name,url,columns = job
    receipt = PUBLIC/"annotations"/(name+".tsv")
    compressed = receipt.with_suffix(".tsv.gz")
    try:
        if not compressed.exists():
            fetch(url,receipt,140)
        data = compressed if compressed.exists() else receipt
        n = sum(1 for _ in mart_rows(data,columns)) if columns else NA
        if data==receipt and receipt.stat().st_size>1000000:
            with receipt.open("rb") as source, compressed.open("wb") as sink:
                with gzip.GzipFile(fileobj=sink,filename="",mode="wb",mtime=0) as dest:
                    shutil.copyfileobj(source,dest)
            receipt.unlink()
            data = compressed
        receipt = data
        state,error = "retrieved",NA
    except (OSError,ValueError) as exc:
        n,state,error = NA,"blocked",str(exc).split(" https://")[0]
    print(name,state,n,error,flush=True)
    return dict(resource=name,url=url,path=rel(receipt) if receipt.exists() else NA,state=state,rows=n,error=error,
                sha256=sha_file(receipt) if receipt.exists() else NA)


def main():
    target = defaultdict(list)
    for r in strict_loci().values():
        target[r["species_id"]].append(r["gene_id"])
    coding = {"biotype":"protein_coding"}
    gene = ("ensembl_gene_id",)
    entrez = gene+("entrezgene_id",)
    jobs = [(f"{s}_GO_target",mart_query(s,{"ensembl_gene_id":",".join(sorted(ids))},GO_ATTRIBUTES),GO_ATTRIBUTES)
            for s,ids in target.items()]
    jobs += [(f"{s}_all_coding",mart_query(s,coding,gene),gene) for s in target]
    jobs += [(f"{s}_GO_background",mart_query(s,coding,GO_ATTRIBUTES),GO_ATTRIBUTES) for s in target]
    jobs += [(f"{s}_Entrez_background",mart_query(s,coding,entrez),entrez) for s in KEGG_MATCHED]
    with ThreadPoolExecutor(5) as pool:
        audits = list(pool.map(download,jobs))
    for code,_,_ in KEGG_MATCHED.values():
        for resource,route in (("release",f"info/{code}"),("KO",f"link/ko/{code}"),("pathway",f"link/pathway/{code}"),
                               ("pathway_names",f"list/pathway/{code}"),("Entrez",f"conv/ncbi-geneid/{code}")):
            audits.append(download((f"KEGG_{code}_{resource}","https://rest.kegg.jp/"+route,())))
            sleep(.4)
    table("annotation_resource_receipts",audits)


if __name__=="__main__":
    main()
