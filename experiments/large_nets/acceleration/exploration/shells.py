"""Observe contact between adjacent Si- and O-dominated convective layers."""

import argparse
from pathlib import Path
import numpy as np
from report import write
from compare import profile, table


def segments(mask):
    switch = np.diff(np.r_[0, mask, 0].astype(int))
    return list(zip(np.flatnonzero(switch == 1), np.flatnonzero(switch == -1), strict=True))


def diagnose(d, names):
    """Increasing, outer-face mass in solar units. Require adjacent dominant layers."""
    m = d["mass"]
    dm = np.diff(np.r_[0.0, m])
    if min(dm) <= 0 or "si28" not in names or "o16" not in names:
        raise ValueError("Invalid mass grid or missing O and Si")
    abundance = np.stack([d[k] for k in names])
    if max(abs(abundance.sum(axis=0) - 1)) > 1e-8:
        raise ValueError("Incomplete composition")
    dom = np.array(names)[abundance.argmax(axis=0)]
    oxygen = segments(dom == "o16")
    silicon = segments(dom == "si28")
    # Select the largest mass of two contiguous, composition-dominated
    # layers, without using a temperature or enclosed-mass cutoff.
    pairs = [(lo, k, hi) for lo, k in silicon for j, hi in oxygen if j == k]
    total_si = dm @ d["si28"]
    row = dict(
        adjacent=len(pairs),
        edge=None,
        si_inner=None,
        o_outer=None,
        conv_gap=None,
        contact=None,
        si_conv_mass=None,
        o_conv_mass=None,
        ca40_peak_in_O=None,
        ca40_mass_in_O=None,
        o16_mass_in_Si=None,
        inward_O_per_s=None,
        mg24_to_si28=(dm @ d["mg24"]) / total_si if total_si else None,
    )
    if not pairs:
        return row
    lo, k, hi = max(pairs, key=lambda b: dm[b[0] : b[2]].sum())
    conv = d["mixing_type"] == 1
    inner = np.flatnonzero(conv[lo:k]) + lo
    outer = np.flatnonzero(conv[k:hi]) + k
    row.update(
        edge=m[k - 1],
        si_inner=m[lo - 1] if lo else 0.0,
        o_outer=m[hi - 1],
        si_conv_mass=dm[inner].sum(),
        o_conv_mass=dm[outer].sum(),
        ca40_peak_in_O=d["ca40"][k:hi].max(),
        ca40_mass_in_O=dm[k:hi] @ d["ca40"][k:hi],
        o16_mass_in_Si=dm[lo:k] @ d["o16"][lo:k],
    )
    if len(inner) and len(outer):
        row.update(conv_gap=m[outer[0] - 1] - m[inner[-1]], contact=int(outer[0] == inner[-1] + 1))
    if "log_sig_mix" in d:
        log_sig = d["log_sig_mix"][k - 1]
        grams_per_solar = d["dm"].sum() / m[-1]
        rate = 10.0**log_sig if log_sig > -99 else 0.0
        row.update(inward_O_per_s=rate * (d["o16"][k] - d["o16"][k - 1]) / grams_per_solar)
    return row


def star(folder):
    hist = table(folder / "LOGS/history.data")
    for model, h, t in zip(
        hist["model_number"], hist["time_step_sec"], np.cumsum(hist["time_step_sec"]), strict=True
    ):
        d = profile(folder, model)
        keys = list(d)
        names = keys[keys.index("burn_num_iters") + 1 : keys.index("zbar_div_abar")]
        names = [name for name in names if name != "velocity"]
        yield dict(case=folder.name, model=int(model), dt=h, seconds=t, **diagnose(d, names))


def archived(path):
    with np.load(path) as data:
        names = data.files[data.files.index("neut") : data.files.index("zn64") + 1]
        d = {k: data[k][::-1] for k in names + ["mass", "mixing_type"]}
    return dict(case=path.stem, model=None, dt=None, seconds=None, **diagnose(d, names))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("folders", nargs="+", type=Path)
    args = ap.parse_args()
    write(args.out, [row for f in args.folders for row in ([archived(f)] if f.suffix == ".npz" else star(f))])
