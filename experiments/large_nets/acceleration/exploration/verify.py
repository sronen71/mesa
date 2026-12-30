"""Recompute the reported screens from committed CSVs, with no MESA or GPU dependency."""

import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PHASES = ("early", "oxygen", "silicon", "iron", "hot")


def rows(name, parent=False):
    root = HERE.parent if parent else HERE
    with (root / "results" / f"{name}.csv").open() as stream:
        data = list(csv.DictReader(stream))
    if not data or any(None in r or None in r.values() for r in data):
        raise ValueError(f"Empty or malformed table: {name}")
    return data


def require(condition, message):
    if not condition:
        raise ValueError(message)


def total(data, field):
    return math.fsum(float(row[field]) for row in data)


def fraction(w, ratio):
    return 1 / (1 + w * (ratio - 1))


def workload(n):
    selected = [
        r
        for r in rows(f"projection_{n}", True)
        if r["weighting"] == "zones" and r["post_iron_cap"].startswith("observed_")
    ]
    (grid,) = [r for r in selected if r["case"] == "grid"]
    stars = [r for r in selected if r["stars"] == "1"]
    require(len(stars) == len(set(r["case"] for r in stars)) == int(grid["stars"]) == 22, "Incomplete grid")
    for code in ("stock", "candidate"):
        seconds = float(grid[f"{code}_seconds"])
        require(math.isclose(total(stars, f"{code}_seconds"), seconds, abs_tol=2e-5), "Star weights")
        for phase in PHASES:
            t = total(stars, f"{code}_{phase}_s")
            require(math.isclose(t, float(grid[f"{code}_{phase}_s"]), abs_tol=2e-5), "Phase costs")
            if code == "candidate":
                require(abs(t / seconds - float(grid[phase + "_share"])) < 5.1e-7, "Phase weight")
    speed = float(grid["stock_seconds"]) / float(grid["candidate_seconds"])
    require(abs(speed - float(grid["projected_speed"])) < 5.1e-7, "Speed")
    print(f"{n} isotopes, 22 stars, {speed:.4f}x stock split")
    return grid, stars


def timing(n, grid, stars):
    for name in ["mixed_hybrid", "cool", "cool_mesh", "grids", "late_split", "warm_split"]:
        pairs = [r for r in rows(name) if r.get("net", r.get("n")) == n]
        for row in pairs:
            phase = row["phase"].replace("hot", "iron")
            if name.startswith("cool"):
                ratio = float(row["trial_step_wall"]) / float(row["base_step_wall"])
                require(int(row["missed_activity"]) == 0 and int(row["matched_profiles"]) > 0, "Cool audit")
            elif name == "mixed_hybrid":
                ratio = float(row["wall_trial"]) / float(row["wall_base"])
                require(
                    row["it_base"] == row["it_trial"] and row["retries_base"] == row["retries_trial"],
                    "Mixed controls",
                )
            else:
                group = [x for x in pairs if x["phase"] == row["phase"]]
                if name == "grids":
                    (base,) = [x for x in group if x["strategy"] == "meshbase" and x["cap"] == "128"]
                else:
                    (base,) = [x for x in group if x["threshold_GK"] == "1" and x["cap"] == row["cap"]]
                ratio = float(row["step_wall"]) / float(base["step_wall"])
                field = "stellar_seconds" if name == "grids" else "seconds"
                require(
                    math.isclose(float(row[field]), float(base[field]), rel_tol=1e-12), "Different durations"
                )
            w = float(grid[phase + "_share"])
            gain = fraction(w, ratio)
            require(float(row["share"]) == w and float(row["prior"]) == float(grid["projected_speed"]), name)
            require(abs(gain * float(row["prior"]) - float(row["conditional"])) < 1e-9, name)
            require(abs((gain - 1) * 100 - float(row["change_pct"])) < 1e-9, name)
        if name == "cool_mesh":
            for mode in ("carry", "hold"):
                batch = [r for r in pairs if r["rule"].startswith(mode + "-")]
                ratio = total(batch, "trial_step_wall") / total(batch, "base_step_wall")

                def change(r):
                    return 100 * (fraction(float(r["silicon_share"]), ratio) - 1)

                highest = max(stars, key=change)
                print(
                    f"  {mode} ({len(batch)} pairs) grid {change(grid):+.2f}%, highest {highest['case']} {change(highest):+.2f}%"
                )
        if name == "late_split":
            require(max(float(r["change_pct"]) for r in pairs) <= 0, "Threshold comparison")


def sharing(n, phase, ref, grid):
    sample = [r for r in rows("sharing") if r["phase"] == phase and r["net"] == n]
    require(len(sample) == int(ref["trial_models"]) + int(ref["candidate_retries"]), "Burn count")
    for row in sample:
        require(row["model_sha256"] == ref["model_sha256"], "Wrong calibration checkpoint")
        require(int(row["cpu"]) + int(row["gpu"]) == int(row["zones"]), "Zone count")
        require(int(row["gpu_accepted"]) + int(row["rerun"]) == int(row["gpu"]), "Fallback count")
        require(float(row["kernel_s"]) <= float(row["queue_s"]) <= float(row["batch_s"]), "GPU timers")
    wall = float(ref["candidate_wall"])
    compute = total(sample, "kernel_s")
    require(math.isclose(total(sample, "batch_s"), float(ref["candidate_burn"]), abs_tol=0.002), "Burn timer")
    transferred = (total(sample, "input_bytes") + total(sample, "output_bytes")) / 1e6
    print(
        f"  {phase} GPU {total(sample, 'gpu'):.0f} CPU {total(sample, 'cpu'):.0f} fallback {total(sample, 'rerun'):.0f}"
    )
    print(
        f"    device work {compute:.4f}s, {100 * compute / total(sample, 'queue_s'):.2f}% of concurrent interval, {100 * compute / wall:.2f}% of step wall, {transferred:.2f} MB"
    )
    if phase == "silicon":
        share = float(grid["silicon_share"])
        speed = float(grid["projected_speed"])
        bound = speed / (1 - share * float(ref["candidate_burn"]) / wall)
        print(
            f"    zero silicon burn cost gives {bound:.3f}x, required silicon time cut for 10x alone {max(0, 1 - speed / 10) / share:.2%}"
        )


def replays(n, grid):
    calibration = rows(f"calibration_{n}", True)
    for case, phase in [("silicon", "silicon"), ("hot", "iron")]:
        (ref,) = [r for r in calibration if r["phase"] == phase]
        sharing(n, phase, ref, grid)
        burn_share = (
            float(grid[phase + "_share"]) * float(ref["candidate_burn"]) / float(ref["candidate_wall"])
        )
        (group,) = [r for r in rows(f"equilibrium_{n}") if r["case"] == case]
        schedule = [r for r in rows(f"scheduling_{n}") if r["case"] == case]
        learned, measured = [
            total(schedule, key) / total(schedule, "temperature_s") for key in ("learning_s", "measured_s")
        ]
        ratios = [1 - float(group["dense_lu_saving"]), learned, measured]
        gain = [100 * (fraction(burn_share, r) - 1) for r in ratios]
        subset = [r for r in rows("local") if r["case"] == phase and r["net"] == n]
        relative = total(subset, "baseline_s") / total(subset, "total_s")
        print(f"  {phase} local replay {relative:.3f}x, conditional grid change if all burning scaled like")
        print(
            f"    dense QSE LU {gain[0]:+.3f}%, learned order {gain[1]:+.3f}%, duration order {gain[2]:+.3f}%"
        )
    refined = rows(f"refined_{n}")
    held = [r for r in rows(f"neural_{n}") if r["holdout"] != "future" and r["method"] == "neural"]
    require(total(held, "test") == total(refined, "converged"), "Neural sample")
    require(total(held, "abundance_ok") == total(held, "gated") == 0, "Neural acceptance")
    print(
        f"  {int(total(held, 'test'))} held-out burns of {int(total(refined, 'count'))} captures, {int(total(refined, 'nominal_in_budget'))} nominal in budget"
    )


def main():
    nets = ("128", "204")
    for n in nets:
        grid, stars = workload(n)
        timing(n, grid, stars)
        replays(n, grid)
    print(f"{int(sum(total(rows(f'equilibrium_{n}'), 'steps') for n in nets))} traced substeps")
    for name in ["reduced_burn", "reduced_tight"]:
        trials = [r for n in nets for r in rows(f"{name}_{n}")]
        passed = [
            r
            for r in trials
            if r["status"] == "ok" and max(float(r["full_error"]), float(r["qse_error"])) <= 1
        ]
        print(
            f"{name} both in budget {len(passed)}/{len(trials)}, steps full {int(total(passed, 'steps_full'))}, reduced {int(total(passed, 'steps_qse'))}"
        )
    for name, count in {
        "mixed": 8,
        "mixed_hybrid": 2,
        "ros": 35,
        "grids": 28,
        "cool": 8,
        "cool_mesh": 10,
        "gear_extended": 16,
        "regional_cost": 32,
        "continuous_shells": 415,
        "late_split": 32,
        "warm_split": 16,
    }.items():
        require(len(rows(name)) == count, "Row count in " + name)
    print("Recorded comparisons verified.")


if __name__ == "__main__":
    main()
