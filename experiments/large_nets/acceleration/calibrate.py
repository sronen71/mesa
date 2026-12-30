"""Normalize paired stellar-step costs to the same reference work."""

import argparse
import json
import math
from pathlib import Path

from census import save
from compare import inspect_run, table


def pair(phase, reference, trial):
    meta=[json.loads((folder/"run.json").read_text()) for folder in (reference, trial)]
    for entry in meta:
        entry.setdefault("effective_net",entry.get("requested_net"))
        entry.setdefault("late_controls",False)
        if entry.get("retry_validation"):
            raise ValueError("Use event statistics for continuous validation tracks")
    if meta[0]["mode"] != "stock":
        raise ValueError("Expected an ordinary split-burn reference")
    for key in ("model_sha256","case","initial_model","net","effective_net","split","variable_t","mesh","mlt","threads",
                "boundary","snapshot","late_controls","eps","dt","initial_dt","wait","start_cpu","duration",
                "stop","initial_net","same_network","age","mass"):
        if meta[0].get(key) != meta[1].get(key):
            raise ValueError(f"Different {key} in {phase}")
    a,b=(inspect_run(folder) for folder in (reference,trial))
    if a["termination"] != meta[0]["stop"] or b["termination"] != meta[1]["stop"]:
        raise ValueError(f"Unexpected stopping condition in {phase}")
    if not math.isclose(a["stellar_seconds"],b["stellar_seconds"],rel_tol=1e-12):
        raise ValueError(f"Unmatched times in {phase}")
    h=table(reference/"LOGS/history.data")
    return dict(phase=phase, model_sha256=meta[0]["model_sha256"], net=meta[0]["net"],
                seconds=a["stellar_seconds"],models=a["accepted"],trial_models=b["accepted"],
                zone_steps=int(sum(h["num_zones"])),zone_iterations=int(h["num_zones"]@h["num_iters"]),
                reference_wall=a["step_wall"],candidate_wall=b["step_wall"],
                reference_burn=sum(v["burn"] for v in a["step_times"]),
                candidate_burn=sum(v["burn"] for v in b["step_times"]),
                reference_retries=a["retries"],candidate_retries=b["retries"],
                reference_newton=a["iterations"],candidate_newton=b["iterations"],
                speed=a["step_wall"]/b["step_wall"])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("--pair", action="append", nargs=3,required=True,metavar=("PHASE","STOCK","TRIAL"))
    args=p.parse_args()
    save(args.out,[pair(tag,Path(a),Path(b)) for tag,a,b in args.pair])


if __name__=="__main__":
    main()
