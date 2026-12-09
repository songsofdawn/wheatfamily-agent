"""在未运行过 Phase 04D 的独立检出和本地证据环境验证复现行为。"""
import csv
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from time import perf_counter

ROOT = Path.cwd()
OUT = Path(__file__).resolve().parent.relative_to(ROOT)
PHASE = OUT.parent / "phase04d"
COMMIT15 = "59cfe281b61d4123e600e577981d92ff711a4f7a"
FILES = ("base.py", "transcripts.py", "test_phase04d.py", "verify.py", "sha256_manifest.tsv")
VERIFY = [sys.executable, "-B", "-X", "utf8", str(PHASE / "verify.py")]
TEST = [sys.executable, "-B", "-X", "utf8", str(PHASE / "test_phase04d.py")]


def git(cwd, *args):
    return subprocess.check_output(["git", *args], cwd=cwd, timeout=100, stderr=subprocess.PIPE)


def checkout(directory, mode):
    clone = Path(directory) / mode
    git(ROOT, "clone", "-q", "--shared", "-n", str(ROOT), str(clone))
    git(clone, "config", "core.autocrlf", "true" if mode == "CRLF" else "false")
    git(clone, "checkout", "-q", "--detach", COMMIT15)
    assert git(clone, "rev-parse", "HEAD").decode().strip() == COMMIT15
    return clone


def run(rows, label, cmd, cwd, expected, contains, env=None):
    start = perf_counter()
    result = subprocess.run(cmd, cwd=cwd, capture_output=True, encoding="utf-8",
                            errors="replace", env=env, timeout=120)
    output = result.stdout + result.stderr
    passed = result.returncode == expected and all(term in output for term in contains)
    rows.append(dict(test=label, expected_exit=expected, observed_exit=result.returncode,
                     status="PASS" if passed else "FAIL", seconds=round(perf_counter()-start, 3),
                     observed=" | ".join(line.strip() for line in output.splitlines()
                                         if any(term in line for term in contains)) if passed else output.strip()))
    print(label, rows[-1]["status"], flush=True)


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def restore_audited_bytes(clone):
    """仅在临时检出补齐第 15 次提交原校验需要的字节。"""
    for row in read_tsv(clone / PHASE / "sha256_manifest.tsv"):
        target = clone / row["path"]
        if not target.is_file():
            source = ROOT / row["path"]
            if not source.is_file():
                raise FileNotFoundError(source)
            target.parent.mkdir(parents=True, exist_ok=True)
            source_stat = source.stat()
            if source_stat.st_dev == target.parent.stat().st_dev:
                os.link(source, target)
            else:
                shutil.copyfile(source, target)
            continue
        data = target.read_bytes()
        if sha256(data).hexdigest() == row["sha256"]:
            continue
        alternate = data.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        if sha256(alternate).hexdigest() != row["sha256"]:
            raise RuntimeError(f"原始清单无法由检出内容复原 {row['path']}")
        target.write_bytes(alternate)


def calibrate_checks(rows):
    check = OUT / "calibrate.py"
    generated = ("calibration_comparison.tsv", "architecture_confusion_matrix.tsv", "reference_panel_v2.tsv",
                 "reference_panel_v2.fasta", "model_hits.tsv", "model_sources.tsv")
    before = {name: sha256((OUT / name).read_bytes()).hexdigest() for name in generated}
    run(rows, "fresh_model_search", [sys.executable, "-B", "-X", "utf8", str(check)], ROOT, 0,
        ("26 条参考", "122 条麦族候选", "7 个原始 HMM"))
    after = {name: sha256((OUT / name).read_bytes()).hexdigest() for name in generated}
    if before != after:
        raise RuntimeError("校准复跑的输出字节不一致")
    comparison = read_tsv(OUT / "calibration_comparison.tsv")
    panel = {r["panel_id"]: r for r in read_tsv(OUT / "reference_panel_v2.tsv")}
    matrices = read_tsv(OUT / "architecture_confusion_matrix.tsv")
    assert len(comparison) == 148 and len(panel) == 26 and len(matrices) == 35
    assert all(int(m["TP"])+int(m["FN"]) == int(m["n_positive"]) and
               int(m["TN"])+int(m["FP"]) == int(m["n_negative"]) for m in matrices)
    assert all(r["frozen_strict"] == "False" for r in comparison if r["cohort"] != "reference")
    assert len({r["sequence_cluster"] for r in panel.values() if r["independent_representative"] == "True"}) == 22
    rows.append(dict(test="calibration_output_repeatability_and_counts", expected_exit=0, observed_exit=0,
                     status="PASS", seconds="NA", observed="6 个生成文件复跑 SHA-256 完全一致，122 个候选冻结严格状态为 False"))


def main():
    rows = []
    with tempfile.TemporaryDirectory(prefix="phase04e-audit-") as directory:
        clone = checkout(directory, "LF")
        run(rows, "original_commit15_verify_clean", VERIFY + ["--check"], clone, 1,
            ("RuntimeError: projects/SDR/phase03b2/config/v03_execution_snapshot.yaml",))
        run(rows, "original_commit15_tests_clean", TEST, clone, 1, ("No module named 'ahocorasick'",))
        crlf_clone = checkout(directory, "CRLF")
        for mode, checked_out in (("LF", clone), ("CRLF", crlf_clone)):
            snapshot = "projects/SDR/phase03b2/config/v03_execution_snapshot.yaml"
            run(rows, "clean_checkout_actual_eol_" + mode, ["git", "ls-files", "--eol", "--", snapshot],
                checked_out, 0, (f"w/{mode.lower()}",))
            for name in FILES:
                shutil.copyfile(ROOT / PHASE / name, checked_out / PHASE / name)
            run(rows, "clean_commit15_repository_" + mode, VERIFY + ["--repository"], checked_out, 0,
                ("通过 161 个文件", "跳过 52"))
            run(rows, "clean_commit15_unittest_" + mode, TEST, checked_out, 0, ("Ran 10 tests", "OK"))
        run(rows, "clean_commit15_local_missing", VERIFY + ["--local"], clone, 1,
            ("证据文件缺失 [ignored_local]",))
        target = clone / "projects/SDR/phase04/prepare.py"
        original = target.read_bytes()
        target.write_bytes(original + b"\n# isolated Phase 04E history probe\n")
        run(rows, "reject_protected_unstaged_change", VERIFY + ["--repository"], clone, 1,
            ("Phase 04 受保护文件发生修改 projects/SDR/phase04/prepare.py",))
        git(clone, "add", "--", target.relative_to(clone).as_posix())
        target.write_bytes(original)
        run(rows, "reject_protected_index_change_reversed_in_worktree", VERIFY + ["--repository"], clone, 1,
            ("Phase 04 受保护文件发生修改 projects/SDR/phase04/prepare.py",))
        git(clone, "update-ref", "--no-deref", "HEAD", COMMIT15 + "^^")
        run(rows, "reject_HEAD_without_historical_ancestor", VERIFY + ["--repository"], clone, 1,
            ("第 14 次提交不在当前 HEAD 的祖先链上",))
        git(clone, "config", "core.autocrlf", "false")
        git(clone, "checkout", "-q", "-f", "--detach", COMMIT15)
        git(clone, "checkout-index", "-a", "-f")
        restore_audited_bytes(clone)
        original_env = os.environ | {"PYTHONPATH": str(ROOT / PHASE / "runs/deps")}
        run(rows, "original_commit15_verify_with_local_evidence", VERIFY + ["--check"], clone, 1,
            ("历史文件状态与第 14 次提交不一致",))
        run(rows, "original_commit15_tests_with_local_evidence", TEST, clone, 1,
            ("FAIL: test_baseline_files_are_preserved", "Ran 10 tests"), env=original_env)

    run(rows, "workspace_repository", VERIFY + ["--repository"], ROOT, 0, ("通过 161 个文件", "跳过 52"))
    run(rows, "workspace_local", VERIFY + ["--local"], ROOT, 0, ("通过 213 个文件", "核验 52"))
    run(rows, "workspace_unittest_with_local", TEST + ["--local-evidence"], ROOT, 0, ("Ran 10 tests", "OK"))
    ga_probe = ("import sys,unittest; sys.path.insert(0,'tests'); "
                "case=unittest.defaultTestLoader.loadTestsFromName("
                "'test_phase02.Phase02Test.test_pyhmmer_real_search_ga_score_requirements'); "
                "sys.exit(not unittest.TextTestRunner(verbosity=2).run(case).wasSuccessful())")
    run(rows, "original_real_pyhmmer_GA_regression", [sys.executable, "-B", "-X", "utf8", "-c", ga_probe],
        ROOT, 0, ("test_pyhmmer_real_search_ga_score_requirements", "Ran 1 test", "OK"))
    calibrate_checks(rows)
    with (OUT / "test_results.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", lineterminator="\n", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return int(any(row["status"] == "FAIL" for row in rows))


if __name__ == "__main__":
    sys.exit(main())
