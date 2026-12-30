"""Verify the first 100 and 1000 km/s iron-core infall crossings.

Compare the reported value with a scan of every accepted profile. Record
both the abundance boundary and the interpolated core mass reported by MESA.
"""
import argparse
import json
import math
from pathlib import Path
import re

import numpy as np

from census import save
from compare import inspect_run, table
from retry_statistics import attempts


def scan_profile(path, core_mass, si_limit):
    """Profile order is surface to center. Velocity is outward in cm/s."""
    with path.open() as f:
        for _ in range(5):
            next(f)
        columns = next(f).split()
        heavy = [i for i,name in enumerate(columns)
                 if (m := re.fullmatch(r"[a-z]+(\d+)", name)) and int(m[1]) > 46]
        if not heavy:
            raise ValueError("Missing heavy-element abundances")
        indices = [columns.index(name) for name in ("zone","mass","velocity","si28")]
        p = np.loadtxt(f, usecols=indices+heavy, ndmin=2)
    if not np.isfinite(p).all() or not np.array_equal(p[:,0], np.arange(1,len(p)+1)):
        raise ValueError(f"Invalid profile {path}")
    mass, infall, silicon = p[:,1], -p[:,2]*1e-5, p[:,3]
    centers = np.flatnonzero((silicon <= si_limit) & (p[:,4:].sum(axis=1) >= 0.1))
    if not centers.size:
        if core_mass > 0:
            raise ValueError(f"Missing Fe boundary {path}")
        return dict(boundary=0, inner_peak=0, peak_zone=0, peak_mass=0, mass_peak=0)
    first = int(centers[0])
    zone = first+int(np.argmax(infall[first:]))
    by_mass = infall[mass <= core_mass]
    return dict(boundary=first+1, inner_peak=max(0.,float(infall[zone])), peak_zone=zone+1,
                peak_mass=mass[zone],mass_peak=max(0.,float(np.max(by_mass, initial=0.))))


def track(name, folder):
    info = json.loads((folder/"run.json").read_text())
    if not info["retry_validation"] or not (info.get("infall_kms") or info.get("collapse")):
        raise ValueError("A validation trajectory with a velocity profile per step is required")
    summary = inspect_run(folder, allow_min_timestep=True)
    if summary["termination"] not in ("fe_core_infall_limit","max_model_number","min_timestep_limit"):
        raise ValueError(f"Unexpected end of trajectory in {folder}")
    log = (folder/"log").read_text()
    hist = table(folder/"LOGS/history.data")
    index = np.loadtxt(folder/"LOGS/profiles.index",skiprows=1,ndmin=2,dtype=int)
    paths = {m:folder/f"LOGS/profile{n}.data" for m,_,n in index}
    trials = attempts(log)
    records = []
    elapsed = 0.
    for j, step in enumerate(summary["step_times"]):
        model = step["model"]
        data = scan_profile(paths[model],hist["fe_core_mass"][j],0.01 if info.get("collapse") else 0.1)
        local = [t for t in trials if t["model"]==model]
        elapsed += step["dt"]
        records.append(dict(method=name,net=info["net"],step=j+1,model=model,dt=step["dt"],
            elapsed_s=elapsed,reported=hist["fe_core_infall"][j], **data,
            core_mass=hist["fe_core_mass"][j], center_ye=hist["center_ye"][j],
            logT=hist["log_center_T"][j], logRho=hist["log_center_Rho"][j],
            energy_error=hist["rel_E_err"][j],iterations=sum(t["iterations"] for t in local),
            retries=sum(t["result"]==2 for t in local),redos=sum(t["result"]==1 for t in local),
            wall_s=step["wall"],burn_s=step["burn"]))
    intervals = []
    for source in ("reported","inner_peak","mass_peak"):
        for speed in (100,1000):
            j = next((k for k,r in enumerate(records) if r[source]>=speed),None)
            if j is None:
                continue
            end = records[j]
            intervals.append(dict(method=name,net=info["net"],input_sha256=info["model_sha256"],
                definition=source,limit_km_s=speed,accepted=end["step"],model=end["model"],
                previous_km_s=records[j-1][source] if j else "",speed_km_s=end[source],
                termination=summary["termination"],elapsed_s=end["elapsed_s"],
                **{key:sum(r[key] for r in records[:j+1])
                   for key in ("retries","redos","iterations","wall_s","burn_s")}))
    failed = [t for t in trials if t["model"] > records[-1]["model"]]
    tail = dict(iterations=sum(t["iterations"] for t in failed),
                retries=sum(t["result"]==2 for t in failed),redos=sum(t["result"]==1 for t in failed))
    if bool(failed) != ("failed_step_wall" in summary):
        raise ValueError(f"Missing clock or attempts for final failure in {folder}")
    if any(sum(r[k] for r in records)+v != summary[k] for k,v in tail.items()):
        raise ValueError(f"Attempt totals are inconsistent in {folder}")
    if not math.isclose(elapsed,summary["stellar_seconds"],rel_tol=1e-12):
        raise ValueError("Incomplete infall clock")
    end = dict(method=name,net=info["net"],input_sha256=info["model_sha256"],
               mesh=info["mesh"],mlt=info.get("mlt") or "suite",late_controls=info["late_controls"],
               refine_infall=info.get("refine_infall",False),
               variable_t=info.get("variable_t"),collapse=info.get("collapse",False),
               termination=summary["termination"],accepted=len(records),model=records[-1]["model"],
               speed_km_s=records[-1]["reported"],peak_km_s=max(r["reported"] for r in records),
               elapsed_s=elapsed,wall_s=summary["step_wall"]+summary.get("failed_step_wall",0),
               failed_step_wall_s=summary.get("failed_step_wall",0),**{key:summary[key] for key in tail})
    crossings = {r["limit_km_s"]:r for r in intervals if r["definition"] == "reported"}
    first = crossings.get(100)
    last = crossings.get(1000)
    reached = last is not None and summary["termination"] == "fe_core_infall_limit"
    if not first or not reached:
        last = None
    # A censored run has a measurable cost after 100, but no step count
    # to 1000. Never extrapolate a crossing from a rejected attempt.
    end.update(reached_1000=reached,first_100=first["accepted"] if first else None,
               post100_wall_s=end["wall_s"]-first["wall_s"] if first else None,
               max_rel_E_error=summary["rel_E_max"])
    for field in ("accepted","elapsed_s","retries","redos","iterations","wall_s","burn_s"):
        end["to_1000_"+field] = last[field]-first[field] if last else None
    return records,intervals,end


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("--track",nargs=2,action="append",required=True,metavar=("LABEL","FOLDER"))
    args=p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    all_steps, all_crossings, ends=[],[],[]
    for label,path in args.track:
        steps,crossings,end=track(label,Path(path))
        ends.append(end)
        all_steps.extend(steps)
        all_crossings.extend(crossings)
        for r in crossings:
            print(label,r["net"],r["definition"],r["limit_km_s"],r["accepted"],r["retries"],r["redos"],
                  round(r["speed_km_s"],3),round(r["wall_s"],3))
    save(args.out/"infall_steps.csv",all_steps)
    save(args.out/"infall_ends.csv",ends)
    if all_crossings:
        save(args.out/"infall_crossings.csv",all_crossings)


if __name__=="__main__":
    main()
