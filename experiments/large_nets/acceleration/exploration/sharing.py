"""Account for CPU and GPU work in the hybrid calibration logs, including retries."""

import argparse
import csv
import json
from pathlib import Path


def extract(model, desc):
    meta = json.loads((model / "run.json").read_text())
    if meta["gpu_mode"] != "hybrid" or not meta["same_network"]:
        raise ValueError("Expected a same-network hybrid restart")
    with (desc / "reactions.txt").open() as f:
        n, m, w = map(int, next(f).split()[:3])
    if n != meta["net"]:
        raise ValueError("Mismatched reaction descriptor")
    log = (model / "log").read_text().splitlines()

    def records(key):
        return [line.split()[1:] for line in log if line.startswith(key + " ")]

    if [line.strip() for line in log if line.startswith("termination code:")] != [
        "termination code: max_age"
    ]:
        raise ValueError(f"Incomplete age run in {model}")
    batches = records("GPU_BATCH")
    shares = records("GPU_SHARE")
    if not batches or len(batches) != len(shares):
        raise ValueError("Incomplete device trace")
    phase = "iron" if meta["case"] == "hot" else meta["case"]
    for i, (b, s) in enumerate(zip(batches, shares, strict=True), 1):
        number, mode, wave, count, submit, ok, cpu, launches, misses, errors = map(int, b[:10])
        threads, ndev, workers = map(int, s[:3])
        if (mode, ndev, workers, launches, ok + misses, count) != (
            2,
            submit,
            cpu,
            1,
            submit,
            cpu + submit,
        ) or s[5:7] != [b[13], b[12]]:
            raise ValueError("Inconsistent launch and work counts")
        yield dict(
            phase=phase,
            net=n,
            model_sha256=meta["model_sha256"],
            batch=i,
            model=number,
            threads=threads,
            resident_zones=wave,
            zones=count,
            gpu=submit,
            gpu_accepted=ok,
            cpu=cpu,
            rerun=misses,
            device_errors=errors,
            input_bytes=8 * submit * (3 + n + m + 10 * w),
            output_bytes=8 * submit * (10 + n),
            setup_s=b[10],
            prepare_s=b[11],
            queue_s=b[12],
            kernel_s=b[13],
            batch_s=b[14],
            cpu_worker_s=s[3],
            last_cpu_s=s[4],
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--sample", action="append", nargs=2, required=True, metavar=("RUN", "DESCRIPTOR"))
    opt = p.parse_args()
    data = [r for model, desc in opt.sample for r in extract(Path(model), Path(desc))]
    with opt.out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=data[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
