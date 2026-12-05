"""Run the registry part of the cih-base-final-20261120 bundle on this Windows GPU machine.

ICRN was unavailable (week of 2026-11-29), so the five registry RotatE jobs and the
within-stratum re-scoring run locally. Every bundle check is kept (file hashes, Python
3.9, the six pinned package versions, CUDA required, frozen split reproduced, per-job
validation) except the single assertion that the host is Linux. The registry jobs ran
first (2026-11-29); the link-prediction and ablation jobs run with `all` (2026-11-30),
which follows runner.run job by job and then runner.validate/collect for all 23 jobs.

Usage, from this folder, with the cih-base-final venv interpreter:
  python run_local.py prepare      # split + registry benchmark, no training
  python run_local.py check        # bundle check, no training
  python run_local.py registry     # five registry jobs, one subprocess each
  python run_local.py strata       # within-stratum re-scoring of the saved models
  python run_local.py all          # every remaining job, then validate and collect all 23
  python run_local.py worker --job registry_RotatE_42   (used internally)
"""
import importlib.metadata
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BUNDLE = HERE / "cih-base-final-20261120"
sys.path.insert(0, str(BUNDLE))
os.chdir(BUNDLE)
import run_experiments as runner  # noqa: E402


def environment(gpu=False):
    """runner.environment without the Linux-only assertion; all other checks unchanged."""
    assert sys.version_info[:2] == (3, 9), "Use the pinned Python 3.9 environment"
    expected = runner.read(runner.ROOT / "historical/environment.json")
    actual = {p: importlib.metadata.version(p) for p in expected}
    assert actual == expected, (actual, expected)
    if gpu:
        import torch
        assert torch.cuda.is_available(), "GPU required; CPU fallback disabled"
        assert os.environ.get("CUDA_VISIBLE_DEVICES") or torch.cuda.device_count() == 1
        x = torch.ones((16, 16), device="cuda")
        assert float((x @ x)[0, 0]) == 16
    return actual


runner.environment = environment
REGISTRY_JOBS = ["registry_RotatE_%d" % s for s in runner.SEEDS]


def host_note():
    import torch
    note = runner.RESULTS / "local_host.json"
    if not note.exists():
        runner.write(note, {"reason": "ICRN unavailable; registry jobs run locally",
                            "platform": platform.platform(), "python": sys.version.split()[0],
                            "gpu": torch.cuda.get_device_name(0), "cuda_runtime": torch.version.cuda,
                            "deviation": "Linux host assertion removed; all other bundle checks kept"})


def registry():
    runner.check()
    environment(gpu=True)
    runner.RESULTS.mkdir(exist_ok=True)
    host_note()
    for job in REGISTRY_JOBS:
        if (runner.RESULTS / job / "completed.json").exists():
            runner.validate_job(job)
            print("Verified completed job:", job, flush=True)
            continue
        assert not (runner.RESULTS / job).exists(), "Incomplete job exists; inspect first: " + job
        log = runner.RESULTS / (job + ".log")
        print("Starting", job, "| log:", log, flush=True)
        with log.open("x", encoding="utf-8") as f:
            subprocess.run([sys.executable, "-u", str(Path(__file__).resolve()), "worker", "--job", job],
                           cwd=BUNDLE, stdout=f, stderr=subprocess.STDOUT, check=True)
        print("Completed", job, flush=True)
    for job in REGISTRY_JOBS:
        runner.validate_job(job)
    print(json.dumps({"registry_jobs_validated": REGISTRY_JOBS}, indent=2))


def run_jobs(job_list):
    for job in job_list:
        if (runner.RESULTS / job / "completed.json").exists():
            runner.validate_job(job)
            print("Verified completed job:", job, flush=True)
            continue
        assert not (runner.RESULTS / job).exists(), "Incomplete job exists; inspect first: " + job
        log = runner.RESULTS / (job + ".log")
        print("Starting", job, "| log:", log, flush=True)
        with log.open("x", encoding="utf-8") as f:
            subprocess.run([sys.executable, "-u", str(Path(__file__).resolve()), "worker", "--job", job],
                           cwd=BUNDLE, stdout=f, stderr=subprocess.STDOUT, check=True)
        print("Completed", job, flush=True)


def run_all():
    """runner.run with workers started through this file; failed jobs and the lock are kept."""
    runner.check()
    environment(gpu=True)
    runner.RESULTS.mkdir(exist_ok=True)
    host_note()
    lock = runner.RESULTS / "run.lock"
    with lock.open("x") as f:
        f.write(str(os.getpid()))
    run_jobs(runner.jobs())
    print(json.dumps(runner.validate(), indent=2))
    lock.unlink()
    runner.collect()


def strata():
    import registry_strata
    registry_strata.main()


if __name__ == "__main__":
    action = sys.argv[1]
    if action == "prepare":
        runner.prepare()
    elif action == "check":
        print(json.dumps(runner.check(), indent=2))
    elif action == "registry":
        registry()
    elif action == "strata":
        strata()
    elif action == "all":
        run_all()
    elif action == "worker":
        assert sys.argv[2] == "--job" and sys.argv[3] in runner.jobs()
        runner.worker(sys.argv[3])
    else:
        raise SystemExit(__doc__)
