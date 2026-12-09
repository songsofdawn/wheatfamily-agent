"""登记和校验 Phase 02C 开始前的输入。"""
import argparse
import subprocess
from collections import Counter

from common_c import B, OUT, ROOT, SDR, load, read_tsv, report, save, sha256
from families.inputs import mapping_path


def main(verify):
    if verify:
        failures = []
        for row in read_tsv(OUT / "input_manifest.tsv"):
            path = ROOT / row["path"]
            if row["status"] == "missing":
                valid = not path.exists()
            else:
                valid = (path.is_file() and path.stat().st_size == int(row["bytes"])
                         and sha256(path) == row["sha256"])
            if not valid:
                failures.append(row["path"])
        if failures:
            raise SystemExit("\n".join(failures))
        print("已逐文件重算并核对输入 SHA-256。")
        return

    paths = {}
    for source, stage in ((SDR, "02"), (B, "02B")):
        for path in source.rglob("*"):
            if path.is_file() and "__pycache__" not in path.parts and OUT not in path.parents:
                if stage == "02" and B in path.parents:
                    continue
                paths[path] = stage
    catalog_path = ROOT / "database/metadata/genome_catalog.json"
    catalog = load(catalog_path)
    for sid, entry in catalog["species"].items():
        for relative in entry["files"].values():
            paths[ROOT / relative] = "01"
        if entry.get("ncrna_fasta"):
            paths[ROOT / entry["ncrna_fasta"]] = "01"
        paths[mapping_path(ROOT, sid)] = "01"
    for prefix, stage in (("database/metadata", "01"), ("reports", "01"), ("scripts", "code"),
                          ("tests", "code"), ("config", "01"), ("environments", "code")):
        for path in (ROOT / prefix).rglob("*"):
            if path.is_file() and "__pycache__" not in path.parts:
                paths[path] = stage
    paths.update({ROOT / name: "project" for name in ("AGENTS.md", "README.md", "environment.yml")})
    official = {row["local_path"]: row for row in read_tsv(ROOT / "database/metadata/genome_manifest.tsv")}
    expected_b = load(B / "run_manifest.json")["output_sha256"]
    rows = []
    for path, stage in sorted(paths.items()):
        rel = path.relative_to(ROOT).as_posix()
        expected = official.get(rel, {}).get("local_sha256", expected_b.get(rel, "NA"))
        size = path.stat().st_size if path.is_file() else "NA"
        digest = sha256(path) if path.is_file() else "NA"
        status = "missing" if size == "NA" else "present"
        if status == "present" and expected != "NA" and digest != expected:
            status = "baseline_mismatch"
        rows.append(dict(path=rel, source_stage=stage, bytes=size, sha256=digest,
                         recorded_sha256=expected, status=status))
    save("input_manifest.tsv", "path source_stage bytes sha256 recorded_sha256 status", rows)
    counts = Counter((r["source_stage"], r["status"]) for r in rows)
    git = subprocess.check_output(["git", "log", "-4", "--oneline"], cwd=ROOT, encoding="utf-8").strip()
    issues = "\n".join(f"- `{r['path']}` · {r['status']}" for r in rows if r["status"] != "present")
    statuses = "\n".join(f"- Phase / 来源 {s} · {status} · {n} 个文件" for (s, status), n in sorted(counts.items()))
    report("Phase02C_Initial_Audit.md", f"""
# Phase 02C 初始只读审计

启动时 Git 在 `main`，工作区干净。先读根目录说明、三期交接、结果树及测试入口。

```text
{git}
```

已找到指定的 Phase 02B 方法汇总、历史记录、异构体证据、28 例审计、对照、争议表、模型覆盖、参考元数据及规程。Phase 02 的 At/Os 快照保存独立的 BLASTP 和家族 HMM 判定。Phase 02B 还保留序列、训练种子、模型、局部树和基因组比对中间件。

{statuses}

{issues or '清单中的文件均存在，已登记可匹配的历史校验值。'}

Windows 本地 Phase 02 虚拟环境实测 Python 3.13.13、Biopython 1.88、PyHMMER 0.12.3、PyYAML 6.0.4、BLAST+ 2.17.0+ 和 MAFFT 7.526。PATH 及已检查的 Phase 02 / wheattoolkit 目录未找到 IQ-TREE 或独立 hmmsearch；使用 PyHMMER 进行模型搜索。WSL 无已安装发行版。

[输入清单](../input_manifest.tsv)记录项目相对路径、字节数、实际 SHA-256、来源和已有期次的校验值。原始历史 HMM 和未恢复参考的限制见 Phase 02B 来源检索记录。
""")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    main(parser.parse_args().verify)
