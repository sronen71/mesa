"""Reconcile MESA histories, per-attempt diagnostics and physical stops.

An accepted-step count alone is not a measure of time to solution. Compare
rejection frequencies on continuous trajectories and on their common prefix.
"""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import re

import numpy as np

from census import save
from compare import inspect_run, table


def attempts(log):
    """Associate retry messages with the failed model, never the next dt limiter."""
    rejected = redo = None
    trials = []
    for line in log.splitlines():
        if line.startswith("REJECT_RES "):
            _, kind, model, iteration, equation, zone, residual, best, factor, dt = line.split()
            limit = float(best)*float(factor)
            rejected = dict(test=kind, model=int(model), iteration=int(iteration),
                            equation=int(equation), zone=int(zone), residual=float(residual),
                            limit=limit, ratio=float(residual)/limit if limit > 0 else "")
        elif "redo with smaller timestep to get closer to stopping target" in line:
            redo = line.split("stopping target",1)[1].strip()
        elif line.startswith("ATTEMPT "):
            _, model, result, iters, proposed, dt, *_ = line.split()
            # A redo has already set dt to its next proposal on return.
            trial = dict(model=int(model), result=int(result), iterations=int(iters),
                         attempted_seconds=float(proposed if int(result)==1 else dt),
                         reason="", test="", iteration="", equation="", zone="",
                         residual="", limit="", ratio="")
            if rejected is not None:
                if rejected["model"] != trial["model"] or trial["result"] != 2:
                    raise ValueError("Rejected residual did not match trial")
                trial.update(rejected)
                rejected = None
            if redo is not None:
                if trial["result"] != 1:
                    raise ValueError("Endpoint search did not match redo")
                trial.update(reason=redo, test="endpoint")
                redo = None
            trials.append(trial)
        elif line.lstrip().startswith("retry:"):
            # MESA appends the model number. A zone can precede it.
            if not trials or trials[-1]["result"] != 2:
                raise ValueError("Orphaned retry")
            trial = trials[-1]
            message, model = line.split("retry:",1)[1].rsplit(None,1)
            if int(model) != trial["model"]:
                raise ValueError("Retry message refers to the wrong model")
            match = re.search(r"\s{2,}([1-9]\d*)\s*$",message)
            if match:
                if trial["zone"] == "":
                    trial["zone"] = int(match[1])
                message = message[:match.start()]
            trial["reason"] = " ".join(message.split())
    if rejected is not None or redo is not None:
        raise ValueError("Incomplete rejection diagnostic")
    return trials


def read(label, folder):
    track = inspect_run(folder)
    config = json.loads((folder/"run.json").read_text())
    at_limit = track["termination"] == config["stop"] and config["steps"] == track["accepted"]
    at_infall = (config["case"] == "hot" and track["termination"] == "fe_core_infall_limit"
                 and track["accepted"] <= config["steps"]
                 and track["fe_core_infall"] >= (config.get("infall_kms") or (1000 if config.get("collapse") else 100)))
    if not (config.get("retry_validation") and config["same_network"] and (at_limit or at_infall)):
        raise ValueError(f"Expected a complete validation trajectory in {folder}")
    h = table(folder/"LOGS/history.data")
    trials = attempts((folder/"log").read_text())
    events = [x for x in trials if x["result"] == 2]
    if len(events) != track["retries"] or any(not x["reason"] for x in events):
        raise ValueError(f"Incomplete retry reasons in {folder}")
    if sum(x["iterations"] for x in trials) != track["iterations"]:
        raise ValueError(f"Attempt and cumulative iteration counts disagree in {folder}")
    counts = Counter(x["model"] for x in events)
    cumulative = np.cumsum([counts[k] for k in h["model_number"]])
    if not np.array_equal(h["num_retries"] - h["num_retries"][0], cumulative - cumulative[0]):
        raise ValueError(f"MESA retry counter and attempted steps disagree in {folder}")
    stops = dict(zip(h["model_number"].astype(int), np.cumsum(h["time_step_sec"]), strict=True))
    return label, config, h, trials, stops, track


def results(tracks):
    if len(set(t[0] for t in tracks)) != len(tracks):
        raise ValueError("Use distinct method names")
    for field in ("model_sha256","case","net","initial_model","effective_net","steps","mesh","split","variable_t","late_controls",
                  "threads","wait","start_cpu","mlt","eps","dt","initial_dt","snapshot","boundary","infall_kms"):
        if len({json.dumps(t[1].get(field)) for t in tracks}) != 1:
            raise ValueError("Different "+field)
    if len({t[1].get("collapse",False) for t in tracks}) != 1:
        raise ValueError("Different infall targets")
    cutoff = min(max(t[4].values()) for t in tracks)
    summaries, failures = [], []
    for label, cfg, history, trials, ends, track in tracks:
        meta = dict(case=cfg["case"],net=cfg["net"],method=label,model_sha256=cfg["model_sha256"])
        for t in trials:
            if t["result"] in (1,2):
                failures.append(dict(**meta, **t, accepted_end_seconds=ends[t["model"]]))
        for scope, limit in (("all",math.inf),("common",cutoff)):
            # Censor a model if its accepted endpoint exceeds the shortest
            # interval. Never count that model's retries alone.
            included = [t for t in trials if ends[t["model"]] <= limit]
            completed = [t for t in included if t["result"] in (0,3)]
            n = len(completed)
            if not n:
                raise ValueError("No common accepted interval")
            retries = [t for t in included if t["result"] == 2]
            redos = [t for t in included if t["result"] == 1]
            reasons = Counter(t["reason"] for t in retries)
            models = {t["model"] for t in retries}
            steps = history["time_step_sec"][:n]
            jumps = sum(c for k,c in reasons.items() if "residual jumped" in k)
            summaries.append(dict(**meta, scope=scope, accepted=n, termination=track["termination"] if n==len(ends) else "censored",
                stellar_seconds=math.fsum(steps), median_step_s=float(np.median(steps)),
                retries=len(retries), redos=len(redos), endpoint_redos=sum(t["test"]=="endpoint" for t in redos),
                affected_models=len(models), retries_per_100_accepted=100*len(retries)/n,
                pct_models_retried=100*len(models)/n, residual_jumps=jumps,
                hard_limits=sum(c for k,c in reasons.items() if "hard limit" in k),
                precheck=sum(c for k,c in reasons.items() if "split precheck" in k),
                density_bounds=sum(c for k,c in reasons.items() if "allowed_logRho" in k),
                iterations=sum(t["iterations"] for t in included),
                failed_iterations=sum(t["iterations"] for t in retries),
                redo_iterations=sum(t["iterations"] for t in redos),
                center_above_7GK=int(np.count_nonzero(history["log_center_T"][:n] >= math.log10(7e9))),
                final_logT=history["log_center_T"][n-1], final_Ye=history["center_ye"][n-1],
                final_infall_km_s=history["fe_core_infall"][n-1],
                max_rel_E_error=np.max(abs(history["rel_E_err"][:n])),
                causes=json.dumps(reasons,sort_keys=True)))
    return summaries, failures


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--track", nargs=2, action="append", required=True, metavar=("LABEL","FOLDER"))
    args = p.parse_args()
    groups = defaultdict(list)
    for label, path in args.track:
        track = read(label,Path(path))
        groups[track[1]["case"],track[1]["net"]].append(track)
    summaries, failures = [], []
    for group in groups.values():
        s,f = results(group)
        summaries.extend(s)
        failures.extend(f)
    args.out.mkdir(exist_ok=True,parents=True)
    save(args.out/"retry_series.csv",summaries)
    fields = ["case","net","method","model_sha256",*attempts("ATTEMPT 1 0 1 1 1")[0],"accepted_end_seconds"]
    with (args.out/"retry_events.csv").open("w",newline="") as f:
        out = csv.DictWriter(f,fieldnames=fields,lineterminator="\n")
        out.writeheader()
        out.writerows(failures)
    for r in summaries:
        if r["scope"]=="all":
            print(r["case"],r["net"],r["method"],r["accepted"],r["retries"],r["residual_jumps"],r["iterations"])


if __name__ == "__main__":
    main()
