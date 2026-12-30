"""Replay an identical stellar matrix with dense, structured and sparse solvers."""

import argparse
import csv
import json
import os
from pathlib import Path
import statistics
import subprocess
import time


def measure(matrix, binary, method, threads, args, deadline):
    start = args.cpu
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_WAIT_POLICY="PASSIVE",
        OMP_PROC_BIND="close",
        OMP_NUM_THREADS=str(threads),
        OMP_PLACES=f"{{{start}}}:{threads}:1",
    )
    remaining = deadline - time.monotonic()
    if remaining <= 0:
        raise TimeoutError("Matrix comparison exceeded allotted time")
    command = [
        "timeout",
        "-k",
        "2s",
        str(remaining),
        "/usr/bin/time",
        "-f",
        "RSS %M",
        "taskset",
        "-c",
        f"{start}-{start + threads - 1}",
        str(binary.resolve()),
        str(matrix / "matrix.bin"),
        method,
        str(args.repeats),
    ]
    proc = subprocess.run(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (args.out / f"{matrix.name}-{method}-{threads}.log").write_text(proc.stdout)
    if proc.returncode:
        raise ValueError(f"{method} failed for {matrix}\n{proc.stdout[-900:]}")
    records = [line.split() for line in proc.stdout.splitlines()]

    def take(tag):
        return [w[1:] for w in records if w and w[0] == tag]

    def median(a, j):
        return statistics.median(float(w[j]) for w in a[1:])

    meta = json.loads((matrix / "run.json").read_text())
    model, n, zones, hydro, mixed, local, groups, reduced = map(int, take("MATRIX")[0])
    if n - hydro != meta["net"] or model != meta["initial_model"] + 1:
        raise ValueError("Matrix and metadata disagree")
    trial = take("TRIAL")
    if [int(v[1]) for v in trial] != list(range(args.repeats + 1)):
        raise ValueError("Missing trials")
    row = dict(
        case=meta["case"],
        model_sha256=meta["model_sha256"],
        model=model,
        species=n - hydro,
        block=n,
        zones=zones,
        structure=hydro,
        mixed_interfaces=mixed,
        local_zones=local,
        independent_groups=groups,
        reduced_zones=reduced,
        method=method,
        threads=threads,
        repetitions=args.repeats,
        cpu=median(trial, 3),
        wall=median(trial, 2),
        us_per_zone=1e6 * median(trial, 3) / zones,
        peak_rss_KiB=int(take("RSS")[0][0]),
        correction_rel=max(float(t[-1]) for t in trial),
        residual_scaled=max(float(v[2]) for v in take("RESIDUAL") if v[0] == method),
    )
    sparse = take("SPARSE")
    if method in ("klu", "umfpack") and len(sparse) != len(trial):
        raise ValueError("Missing sparse solver statistics")
    for j, key in enumerate(
        ("nnz", "pack_cpu", "order_cpu", "factor_cpu", "solve_cpu", "factor_nnz", "solver_peak_bytes")
    ):
        row[key] = median(sparse, j) if sparse else None
    row["fill"] = row["factor_nnz"] / row["nnz"] if sparse else None
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("captures", nargs="+", type=Path)
    p.add_argument("--threads", type=int, default=20)
    p.add_argument("--cpu", type=int, default=0)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--budget", type=float, default=250)
    args = p.parse_args()
    if not 0 < args.budget <= 295 or min(args.repeats, args.threads) < 1 or args.cpu < 0:
        p.error("Check budget, repetitions and CPU allocation")
    deadline = time.monotonic() + args.budget
    args.out.mkdir(parents=True)
    methods = [(method, 1) for method in ("cyclic", "thomas", "schur", "klu", "umfpack")]
    if args.threads > 1:
        methods.extend((method, args.threads) for method in ("cyclic", "schur"))
    with (args.out / "scaling.csv").open("w") as f:
        writer = None
        for matrix in args.captures:
            for method, threads in methods:
                row = measure(matrix, args.binary, method, threads, args, deadline)
                if writer is None:
                    writer = csv.DictWriter(f, row.keys(), lineterminator="\n")
                    writer.writeheader()
                writer.writerow({k: f"{v:.10g}" if isinstance(v, float) else v for k, v in row.items()})
                f.flush()
                print(
                    matrix.name,
                    method,
                    threads,
                    f"{row['cpu']:.5g} CPU s, {row['residual_scaled']:.3g} residual",
                    flush=True,
                )


if __name__ == "__main__":
    main()
