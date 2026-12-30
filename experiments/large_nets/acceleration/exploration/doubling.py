"""Step doubling on identical, fixed mass grids using independently evolved stellar profiles."""

import argparse
from pathlib import Path
import numpy as np
from grid_check import endpoint, metrics
from report import write
from compare import profile, shell


def doubling(root, phase, n, h):
    paths = [root / f"reg-{phase}-{n}-{dt}" for dt in (h, h // 2)]
    (meta, coarse, left, _), (other, fine, right, _) = map(endpoint, paths)
    if any(meta[k] != other[k] for k in ("net", "split", "model_sha256", "duration", "mode", "mlt")):
        raise ValueError("Unmatched restarts")
    if any(d["mesh"] != "fixed" for d in (meta, other)):
        raise ValueError("Moving mesh")
    if not np.array_equal(left["mass"], right["mass"]):
        raise ValueError("Mass grid changed")
    row = dict(
        phase=phase,
        n=n,
        h=h,
        wall=coarse["step_wall"],
        fine_wall=fine["step_wall"],
        steps=coarse["accepted"],
        half_steps=fine["accepted"],
    )
    row.update({"final_" + k: v for k, v in metrics(right, left).items()})
    a, b = coarse["step_times"], fine["step_times"]
    if [a[0]["dt"], b[0]["dt"], b[1]["dt"]] != [h, h / 2, h / 2]:
        # A failed full step is a failure of the trial. Never compare different endpoints.
        row.update(
            first="rejected",
            isotope="",
            mass="",
            mix_full="",
            mix_half="",
            next_limit="",
            x_error="",
            T_error="",
            ye_error="",
            motion_in_widths="",
            overhead="",
        )
        return row
    trial = profile(paths[0], a[0]["model"])
    ref = profile(paths[1], b[1]["model"])
    if not np.array_equal(trial["mass"], ref["mass"]):
        raise ValueError("Mass grid changed")
    d = metrics(ref, trial)
    names = list(ref)
    isotopes = names[names.index("burn_num_iters") + 1 : names.index("zbar_div_abar")]
    key = max(isotopes, key=lambda name: max(abs(trial[name] - ref[name])))
    j = np.argmax(abs(trial[key] - ref[key]))
    if not np.isclose(abs(trial[key][j] - ref[key][j]), d["abs_X"], rtol=1e-10, atol=0):
        raise ValueError("Expected a shared mass grid")
    thermal = d["abs_logT"] * np.log(10)
    motion = d["peak_shift"] / shell(ref)[1]
    # Use the shared variance target and resolve the peak within the
    # narrower of its two half-maximum widths. Keep the MESA caps.
    tolerance = 1e-3
    width = min(shell(ref)[1], shell(trial)[1])
    err = max(thermal / tolerance, d["abs_X"] / tolerance, d["abs_ye"] / tolerance, d["peak_shift"] / width)
    proposal = h / np.sqrt(err) if err else float("inf")
    row.update(
        first="matched",
        isotope=key,
        mass=ref["mass"][j],
        mix_full=int(trial["mixing_type"][j]),
        mix_half=int(ref["mixing_type"][j]),
        next_limit=min(proposal, a[1]["dt"]),
        x_error=d["abs_X"],
        T_error=thermal,
        ye_error=d["abs_ye"],
        motion_in_widths=motion,
        overhead=(b[0]["wall"] + b[1]["wall"]) / a[0]["wall"],
    )
    return row


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--root", type=Path, default=Path.cwd())
    args = ap.parse_args()
    write(
        args.out,
        [doubling(args.root, p, n, h) for n in (128, 204) for p in ("silicon", "hot") for h in (128, 64)],
    )
