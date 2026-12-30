"""Compare the same four short H-burning restarts on four pinned CPUs."""

import argparse
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from compare import compare


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("binaries", type=Path)
    p.add_argument("model", type=Path)
    p.add_argument("--cpu", type=int, default=0)
    a = p.parse_args()
    start = time.monotonic()
    a.out.mkdir(parents=True)

    def directory(count, i):
        return a.out / f"{count}-{i}"

    def run(count, i):
        path = directory(count, i)
        threads = 4 // count
        remaining = 270 - (time.monotonic() - start)
        if remaining <= 0:
            raise TimeoutError("Grid comparison exceeded budget")
        cmd = [
            sys.executable,
            "-B",
            str(Path(__file__).with_name("bench.py")),
            "hydrogen",
            str(path),
            str(a.binaries),
            "--model",
            str(a.model),
            "--mesh",
            "fixed",
            "--split",
            "0",
            "--steps",
            "4",
            "--dt",
            "5e10",
            "--mode",
            "schur",
            "--threads",
            str(threads),
            "--cpu",
            str(a.cpu + i % count * threads),
            "--budget",
            str(remaining),
        ]
        return json.loads(subprocess.check_output(cmd))

    results = {}
    for count in (4, 2, 1):
        t = time.monotonic()
        jobs = []
        with ThreadPoolExecutor(count) as pool:
            for first in range(0, 4, count):
                tasks = [pool.submit(run, count, i) for i in range(first, first + count)]
                jobs.extend(task.result() for task in tasks)
        results[count] = dict(
            workers=count,
            wall=time.monotonic() - t,
            cpu=sum(r["cpu"] for r in jobs),
            step_cpu=sum(r["step_cpu"] for r in jobs),
            runs=jobs,
        )
    for count in (2, 4):
        comparisons = [compare(directory(1, i), directory(count, i)) for i in range(4)]
        results[count]["max_X"] = max(d["abs_X"] for c in comparisons for d in c["profiles"])
        results[count]["max_ye"] = max(d["abs_ye"] for c in comparisons for d in c["profiles"])
    elapsed = time.monotonic() - start
    if elapsed > 295:
        raise TimeoutError("Grid checks exceeded budget")
    report = json.dumps(dict(batch_seconds=elapsed, results=results), indent=2, allow_nan=False)
    (a.out / "result.json").write_text(report + "\n")
    print(report)


if __name__ == "__main__":
    main()
