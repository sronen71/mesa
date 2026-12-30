"""Project matched wall-time samples onto the published grid.

A sensitivity calculation, not a simulation of the modern timestep count.
No ratio from a coupled-versus-split comparison is credited to either side.
"""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

from census import PHASES, save


def rows(path):
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def observed_counts(directory, net, initial_sha):
    """Count both sides of the 7 GK split on one completed, continuous run."""
    runs = [r for r in rows(directory/"infall_ends.csv")
            if int(r["net"]) == net and r["input_sha256"] == initial_sha
            and r["reached_1000"] == "True" and r["termination"] == "fe_core_infall_limit"]
    if len(runs) != 1:
        raise ValueError("Need exactly one completed trajectory from the early iron timing checkpoint")
    run = runs[0]
    steps = [r for r in rows(directory/"infall_steps.csv")
             if r["method"] == run["method"] and int(r["net"]) == net]
    if [int(r["step"]) for r in steps] != list(range(1,int(run["accepted"])+1)):
        raise ValueError("Missing or duplicate trajectory rows")
    if (not steps or float(steps[0]["reported"]) >= 100 or float(steps[-1]["reported"]) < 1000
            or int(steps[-1]["model"]) != int(run["model"])
            or any(not math.isfinite(float(r["logT"])) for r in steps)):
        raise ValueError("Invalid infall trajectory")
    hot = sum(float(r["logT"]) >= math.log10(7e9) for r in steps)
    return {"iron":len(steps)-hot, "hot":hot}


def rescale_post_iron(cases, counts):
    """Preserve each archived phase's zones and iterations per model.

    Apply one observed pair of model counts to both sides. The checkpoint
    already has an iron core, so this is a workload sensitivity only.
    """
    def replace(r):
        if r["phase"] not in counts:
            return r
        old, new = int(r["models"]), counts[r["phase"]]
        if old <= 0 or new < 0:
            raise ValueError("Cannot scale an empty phase")
        return dict(r, models=new, zone_steps=float(r["zone_steps"])*new/old,
                    zone_iterations=float(r["zone_iterations"])*new/old)
    return {name:[replace(r) for r in history] for name,history in cases.items()}


def phase_costs(histories, samples, after_iron, scale):
    # Establish a unit cost for exactly the same physical interval on
    # each side. If one run retries or needs an extra model, retain the
    # full cost of those attempts. Use ONE reference denominator for both.
    sample = {r["phase"]: r for r in samples}
    if len(sample) != len(samples):
        raise ValueError("Duplicated timing samples")
    if scale not in ("zones", "models", "iterations"):
        raise ValueError(f"Unknown weighting {scale}")
    costs = {}
    for r in histories:
        stage = r["phase"]
        tag = r["case"].partition("-")[0] + "_hot" if stage == "hot" else stage
        c = sample[tag]
        zones = float(c["zone_steps"])
        work = float(r["zone_steps"]) / zones
        assembly = work
        if scale == "iterations":
            assembly = float(r["zone_iterations"]) / float(c["zone_iterations"])
        elif scale == "models":
            assembly = work = float(r["models"]) / float(c["models"])
        total = []
        for side in ("reference", "candidate"):
            burn = float(c[side+"_burn"])
            remainder = float(c[side+"_wall"]) - burn
            if burn < 0 or remainder < 0:
                raise ValueError(f"Invalid timers for {tag}")
            total.append(burn * work + remainder * assembly)
        if stage in costs:
            raise ValueError(f"Duplicate stage {stage}")
        costs[stage] = total
    if set(costs) != set(PHASES):
        raise ValueError("Missing phase")
    post = sum(int(h["models"]) for h in histories if h["phase"] in ("iron","hot"))
    if after_iron is not None:
        # A sensitivity only. Preserve the ratios of hot/other post-Fe
        # cells, and never increase a sequence's post-iron workload.
        factor = min(1.0, after_iron/post) if post else 1.0
        for stage in ("iron", "hot"):
            costs[stage] = [value * factor for value in costs[stage]]
    return costs


def summarize(costs):
    base, trial = (sum(col) for col in zip(*costs.values(), strict=True))
    if base <= 0 or trial <= 0:
        raise ValueError("Nonpositive total work")
    return dict(stock_seconds=base, candidate_seconds=trial, target_seconds=base/10,
                stock_late_share=1-costs["early"][0]/base,
                stock_hot_share=costs["hot"][0]/base, stock_pre_iron_share=(base-sum(costs[k][0] for k in ("hot","iron")))/base,
                projected_speed=base/trial, further_wall_reduction_for_10x=max(0,1-base/trial/10),
                **{phase+"_share":costs[phase][1]/trial for phase in PHASES},
                **{"stock_"+phase+"_s":costs[phase][0] for phase in PHASES},
                **{"candidate_"+phase+"_s":costs[phase][1] for phase in PHASES})


def project(histories, samples, after_iron, scale):
    return summarize(phase_costs(histories, samples, after_iron, scale))


def grid(cases, samples, after_iron, scale):
    """Sum CPU+GPU wall costs for identical stars before taking any ratio."""
    by_case = {name:phase_costs(data,samples,after_iron,scale) for name,data in cases.items()}
    for name, costs in by_case.items():
        yield name, 1, summarize(costs)
    for name in ("single", "binary", "grid"):
        group = [v for k,v in by_case.items() if name == "grid" or k.startswith(name+"-")]
        if not group:
            continue
        total = {p:[sum(cost[p][side] for cost in group) for side in (0,1)] for p in PHASES}
        yield name, len(group), summarize(total)



def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("history", type=Path, help="phase_work.csv from census.py")
    p.add_argument("samples", type=Path, help="matched timings from calibrate.py")
    p.add_argument("output", type=Path)
    p.add_argument("--trajectory", type=Path,
                   help="Also model the observed iron and hot counts from a completed infall.py analysis")
    args=p.parse_args()
    cases = defaultdict(list)
    samples = list(rows(args.samples))
    for h in rows(args.history):
        if h["status"] == "complete":
            cases[h["case"]].append(h)
    sizes = {row["phase"]:int(row["net"]) for row in samples}
    late = {n for phase,n in sizes.items() if phase != "early"}
    if len(late) != 1:
        raise ValueError("Use a single network size for all late phases")
    results = []
    scenarios = [(cases,cap,cap or "historical") for cap in (None,1000,200)]
    if args.trajectory:
        initial = next(row["model_sha256"] for row in samples if row["phase"] == "iron")
        counts = observed_counts(args.trajectory,next(iter(late)),initial)
        scenarios.append((rescale_post_iron(cases,counts),None,
                          f"observed_{counts['iron']}_iron_{counts['hot']}_hot"))
    for histories,after_iron,label in scenarios:
        for scale in ("zones","iterations","models"):
            for case, count, values in grid(histories,samples,after_iron,scale):
                results.append(dict(case=case, stars=count, early_net=sizes["early"], late_net=next(iter(late)),
                                    post_iron_cap=label, weighting=scale,
                                    **{k:round(v,6) for k,v in values.items()}))
    save(args.output, results)
    for row in results:
        if row["case"] in ("single-20","binary-20","grid") and row["weighting"] == "zones":
            print(row["case"],row["post_iron_cap"],round(row["projected_speed"],2),
                  round(row["stock_late_share"],3),round(row["stock_hot_share"],3))


if __name__ == "__main__":
    main()
