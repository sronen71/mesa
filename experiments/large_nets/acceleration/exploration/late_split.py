"""Compare fixed-network split temperatures with matched coupled refinement."""

import argparse
from pathlib import Path
from report import write, project
from compare import compare, profile, table


def temperatures(root, phase, n, caps, prefix="late", temperatures_gk=(0, 1, 2, 4)):
    def folder(h, t):
        return root / f"{prefix}-{phase}-{n}-{h}-{t}"

    ref = folder(min(caps), 0)
    for h in caps:
        default = folder(h, 1)
        base = compare(ref, default, energy=True)
        for t in temperatures_gk:
            trial = folder(h, t)
            pair = base if t == 1 else compare(ref, trial, energy=True)
            r, q = pair["runs"]
            if not r["termination"] == q["termination"] == "max_age":
                raise ValueError("Incomplete comparison")
            d = pair["profiles"][-1]
            hist = table(trial / "LOGS/history.data")
            zones = [(profile(trial, m)["burn_num_iters"] > 0).sum() for m in hist["model_number"]]
            row = dict(
                phase=phase,
                net=n,
                cap=h,
                threshold_GK=t,
                ref_cap=min(caps),
                seconds=q["stellar_seconds"],
                steps=q["accepted"],
                retries=q["retries"],
                iterations=q["iterations"],
                split_min=min(zones),
                split_max=max(zones),
                step_wall=q["step_wall"],
                step_cpu=q["step_cpu"],
                peak_energy_error=q["rel_E_max"],
                accumulated_energy_error=q["rel_run_E"],
            )
            for key in (
                "abs_X",
                "isotope",
                "core_abs_X",
                "isotope_mass_l1_msun",
                "abs_ye",
                "abs_entropy",
                "abs_logT",
                "abs_logRho",
                "mixing_mismatch_msun",
                "core_mixing_mismatch_msun",
                "heating_rel_l1",
                "nuclear_neutrino_rel_l1",
                "thermal_neutrino_rel_l1",
            ):
                row[key] = d[key]
            (pr, wr), (pt, wt) = d["peak_width_msun"]
            row.update(peak_shift_msun=abs(pt - pr), width_change_msun=abs(wt - wr))
            for name, source in pair["fixed_mesh_sources"].items():
                x = source["reference_erg"]
                row[name + "_ref_erg"] = x
                row[name + "_signed_rel"] = (source["trial_erg"] - x) / abs(x) if x else None
                row[name + "_profile_rel_l1"] = source["profile_rel_l1"]
            row.update(
                project(n, "iron" if phase == "hot" else phase, q["step_wall"] / base["runs"][1]["step_wall"])
            )
            yield row


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--root", type=Path, default=Path.cwd())
    ap.add_argument("--prefix", default="late")
    ap.add_argument("--temperatures", type=int, nargs="+", default=[0, 1, 2, 4])
    ap.add_argument("--phases", nargs="+", default=["silicon", "hot"])
    ap.add_argument("--caps", type=int, nargs="+", default=[32, 16])
    ap.add_argument("--nets", type=int, nargs="+", default=[128, 204])
    args = ap.parse_args()
    write(
        args.out,
        [
            r
            for n in args.nets
            for phase in args.phases
            for r in temperatures(args.root, phase, n, args.caps, args.prefix, args.temperatures)
        ],
    )
