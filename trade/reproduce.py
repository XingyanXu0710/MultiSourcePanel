"""Prepare monthly import data, estimate the models and generate the tables and figures."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
READER = ROOT / "runs/reader"
FULL, PAPER = "runs/blocked_cv", "runs/paper_cv"
ENV = os.environ.copy()
ENV.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1")
SOURCES = ("joint", "metals", "machinery")


def run(*args):
    command = list(map(str, args))
    print("Running", subprocess.list2cmdline(command), flush=True)
    subprocess.run(command, cwd=ROOT, env=ENV, check=True)


def py(script, *args):
    run(sys.executable, ROOT / "scripts" / script, *args)


def inputs(show=False, strict=False):
    """The manifest contains filenames, provider URLs and hashes only."""
    items = json.loads((ROOT / "data/sources.json").read_text(encoding="utf-8"))
    missing, changed = [], []
    if len(items) != 49 or len({row["path"] for row in items}) != 49:
        raise ValueError("Expected 49 separate source files.")
    for row in items:
        name = row["path"]
        file = ROOT / name
        if show:
            print(name, row["url"], sep="\t")
        elif not file.is_file():
            missing.append(name)
        elif hashlib.sha256(file.read_bytes()).hexdigest() != row["sha256"]:
            changed.append(name)
    if show:
        return
    if changed:
        print("Different file hashes. Providers may revise data or metadata.", *changed, sep="\n")
    if missing:
        raise SystemExit("Missing downloads. See trade/data/README.md.\n" + "\n".join(missing))
    if strict and changed:
        raise SystemExit("The supplied files do not match all study vintages.")
    print(f"Found {len(items)} original files. Exact hashes: {len(items)-len(changed)}.")


def options():
    parser = argparse.ArgumentParser(description=__doc__, epilog=(
        "all runs the complete selection, refits and exhibits. paper scores only "
        "the published structure, without reselecting. Both start from original files."))
    parser.add_argument("action", choices=[
        "sources", "verify", "panel", "raw", "sample", "prepare", "smoke", "cv", "cv-audit",
        "export-oof", "refit", "refit-single", "identify", "tables", "profiles", "partitions",
        "seasonality", "evidence", "all", "paper"])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--rscript", default=os.environ.get("RSCRIPT") or shutil.which("Rscript"))
    parser.add_argument("--source", choices=("all", *SOURCES), default="all")
    parser.add_argument("--strict", action="store_true", help="Require matching raw-file hashes")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.source != "all" and args.action not in ("cv", "prepare", "smoke", "cv-audit",
                                                     "export-oof", "refit-single"):
        parser.error("This task uses all specifications.")
    if args.action == "refit-single" and args.source not in ("metals", "machinery"):
        parser.error("Choose --source metals or --source machinery.")
    return args


def reporting_run():
    meta = READER / "run_metadata.json"
    if not meta.exists():
        raise SystemExit("No local estimates. First run 'all' or 'paper'.")
    cv = json.loads(meta.read_bytes())["cv_dir"]
    if cv not in (FULL, PAPER):
        raise SystemExit("Unknown fit scope.")
    return cv


def report(action, cv):
    # Never combine a fixed-structure score with an independently selected ranking.
    if cv != reporting_run():
        raise SystemExit("The current analysis exports belong to another run.")
    output = "output" if cv == FULL else "output/fixed"
    scripts = {"tables": "build_tables_figures.py", "profiles": "build_extended_profiles.py",
               "partitions": "build_partition_comparison.py",
               "seasonality": "build_group_factor_seasonality.py",
               "evidence": "build_current_evidence.py"}
    if action in ("tables", "profiles", "seasonality", "evidence"):
        py("reader_external.py")
    keys = list(scripts) if action == "tables" else (
        ["profiles", "partitions", "evidence"] if action == "evidence" else [action])
    for key in keys:
        py(scripts[key], "--output-dir", output)
    print("Outputs:", ROOT / output)


def main():
    a = options()
    task = a.action
    if task in ("sources", "verify", "all", "paper"):
        inputs(show=task == "sources", strict=a.strict)
        if task == "sources":
            return
        py("reader_external.py", "--check")
        if task == "verify":
            return
    if task == "sample":
        return py("prepare_sample.py")
    plotting = ("tables", "profiles", "partitions", "seasonality", "evidence")
    cv = PAPER if task == "paper" else FULL
    if task in (*plotting, "identify"):
        cv = reporting_run()
    ENV["TRADE_CV_DIR"] = cv
    if task in plotting:
        return report(task, cv)
    if not a.rscript and task != "cv-audit":
        raise SystemExit("Install R and put Rscript on PATH, or pass --rscript.")
    if a.rscript:
        ENV["RSCRIPT"] = str(a.rscript)

    def r(script, *extra):
        run(a.rscript, "--vanilla", ROOT / "scripts" / script, *extra)

    def blocked(stage):
        dest = "runs/cv_audit" if stage == "audit" else cv
        args = ("blocked_cv/run.py", "--stage", stage, "--source", a.source,
                "--input", cv, "--out", dest, "--workers")
        try:
            py(*args, a.workers)
        except subprocess.CalledProcessError:
            # On Windows, concurrent Rcpp builds can contend for a locked DLL.
            # Keep the validated checkpoints and fill missing shards once in serial.
            if os.name != "nt" or a.workers == 1 or stage not in ("all", "paper"):
                raise
            logs = (ROOT / cv).glob("*/logs/worker_*.log")
            if not any("Kernel compilation failed" in log.read_text(errors="replace") for log in logs):
                raise
            print("Retrying after a Windows kernel build failure with one worker.", flush=True)
            py(*args, 1)

    if task in ("raw", "panel", "all", "paper"):
        py("reader_panel.py")
        py("prepare_sample.py")
        if task in ("raw", "panel"):
            return
    if task == "identify":
        return r("normalize_identification.R")
    if task in ("prepare", "smoke"):
        blocked(task)
        if task == "smoke":
            r("blocked_cv/verify_smoke.R", "--out", cv, "--source", a.source)
        return
    if task == "cv-audit":
        return blocked("audit")
    if task in ("cv", "all", "paper"):
        blocked("paper" if task == "paper" else "all")
        if task == "cv":
            return
    if task in ("all", "paper", "export-oof", "refit", "refit-single"):
        blocked("export")
        if task == "export-oof":
            return
        blocked("refit")
        if task == "refit-single":
            return
        # The comparison uses the joint structure for both single-source fits.
        if cv == FULL:
            joint = json.loads((ROOT / cv / "joint/summary.json").read_bytes())
            if joint["winner"]["id"] != 1:
                raise SystemExit(f"The joint CV minimum differs from the paper. See {cv}/joint/cv_ranking.csv.")
        for source in SOURCES:
            summary = json.loads((ROOT / cv / source / "full_fit_summary.json").read_bytes())
            if summary["candidate"]["id"] != 1:
                raise SystemExit(f"{source}: the comparison fit differs from the paper. "
                                 f"See {cv} for the new rankings, predictions and estimates.")
        r("run_analysis.R", "--workers", min(a.workers, 40))
        r("audit_refit.R")
        r("normalize_identification.R")
        if task in ("all", "paper"):
            report("tables", cv)


if __name__ == "__main__":
    main()
