"""Measure short convection and overshoot sensitivity without assigning speed gains."""

import argparse
from pathlib import Path
from grid_check import endpoint, metrics
from report import write
from shells import star


def pairs(root, n):
    paths = {
        k: [root / f"boundary-{n}-{k}-{cap}" for cap in ("32", "16", "32.3125")]
        for k in ("Cox-off", "TDC-off", "Cox-normal")
    }
    data = {}
    for key, folders in paths.items():
        for f in folders:
            meta, run, p, _ = endpoint(f)
            s = list(star(f))
            config = (f / "inlist_to_cc").read_text()
            if any(
                (f"overshoot_scheme({i}) = 'none'" in config) != key.endswith("-off") for i in range(1, 5)
            ):
                raise ValueError("Unexpected overshoot configuration")
            if meta["mlt"] != key.split("-")[0] or meta["mesh"] != "fixed":
                raise ValueError("Unexpected convection controls")
            data[f] = meta, run, p, s

    def compare(a, b, change):
        m, r, p, s = data[a]
        other, trial, q, t = data[b]
        if any(m[k] != other[k] for k in ("model_sha256", "net", "duration", "mode", "split")):
            raise ValueError("Mismatched controls")
        return dict(
            n=n,
            test=change,
            reference=a.name,
            trial=b.name,
            steps=trial["accepted"],
            first_dt=t[0]["dt"],
            initial_age_spacing=m["age_resolution"],
            steps_in_contact=sum(x["contact"] == 1 for x in t),
            resolved_gaps=sum(x["conv_gap"] is not None for x in t),
            last_gap=t[-1]["conv_gap"],
            edge_shift=t[-1]["edge"] - s[-1]["edge"],
            oxygen_shift=t[-1]["o16_mass_in_Si"] - s[-1]["o16_mass_in_Si"],
            calcium_shift=t[-1]["ca40_mass_in_O"] - s[-1]["ca40_mass_in_O"],
            **metrics(p, q),
        )

    for coarse, refined, perturbed in paths.values():
        yield compare(refined, coarse, "halving")
        yield compare(coarse, perturbed, "initial_step")
    for j in (0, 1, 2):
        yield compare(paths["Cox-off"][j], paths["TDC-off"][j], "convection")
        yield compare(paths["Cox-off"][j], paths["Cox-normal"][j], "overshoot")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--root", type=Path, default=Path.cwd())
    args = ap.parse_args()
    write(args.out, [r for n in (128, 204) for r in pairs(args.root, n)])
