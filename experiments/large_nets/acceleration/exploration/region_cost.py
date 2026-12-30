"""Apply the regional consistency screen to unmodified adaptive step sequences."""

import argparse
from pathlib import Path
import numpy as np
from regional import replay, screen, states
from packets import load
from report import project, write


def costs(folder, net):
    meta, data, seq = states(folder, net)
    phase = "silicon" if meta["case"] == "silicon" else "iron"
    steps = data["step_times"]
    assert len(seq) == len(steps)
    rows = []
    for mode in ["free", "connected", "flux", "radiative"]:
        for ratio in [2, 4]:
            trials = []
            saved = 0.0
            skipped = 0.0
            moving = 0.0
            weak = 0.0
            redo = 0.0
            weak_blocks = 0
            for i in range(3, len(seq) - ratio + 1, ratio):
                r = replay(seq[i - 3 : i], seq[i : i + ratio], meta["split"], meta["tolerance"], mode, net)
                # Leave the final global synchronization step and every burn.
                # Count zero overhead, even on failure. The option to skip
                # a rejected update without paying for it is deliberately
                # optimistic. Only accepted blocks can yield any savings.
                possible = r["quiet"] * sum(max(0.0, s["wall"] - s["burn"]) for s in steps[i : i + ratio - 1])
                saved += possible if screen(r, net, meta["tolerance"]) else 0.0
                moving += possible if screen(dict(r, bridge=False), net, meta["tolerance"]) else 0.0
                skipped += possible
                if screen(dict(r, bridge=r["switched_exchange"] > meta["tolerance"]), net, meta["tolerance"]):
                    weak += possible
                    weak_blocks += 1
                else:
                    # Repeat only nonburn work on the fast group and re-use
                    # all prior burns optimistically, with no additional cost.
                    redo += (1 - r["quiet"]) * sum(
                        max(0.0, s["wall"] - s["burn"]) for s in steps[i : i + ratio - 1]
                    )
                trials.append(r)
            if not trials:
                raise ValueError("Insufficient accepted steps")
            summary = dict(
                phase=phase,
                net=net.n,
                mode=mode,
                ratio=ratio,
                steps=len(seq),
                duration=data["stellar_seconds"],
                wall=data["step_wall"],
                retries=data["retries"],
                blocks=len(trials),
                passed=sum(screen(t, net, meta["tolerance"]) for t in trials),
                changed_edges=sum(t["bridge"] for t in trials),
                contacts=sum(t["contact"] for t in trials),
                max_switched_exchange=max(t["switched_exchange"] for t in trials),
                weak_passed=weak_blocks,
                weak_ideal_pct=project(net.n, phase, 1 - weak / data["step_wall"])["change_pct"],
                with_replay_pct=project(net.n, phase, 1 - (weak - redo) / data["step_wall"])["change_pct"],
                mean_quiet=np.mean([t["quiet"] for t in trials]),
                peak_energy=max(t["energy_error"] for t in trials),
                peak_X=max(t["abs_X"] for t in trials),
                peak_pressure=max(t["max_pressure_prediction"] for t in trials),
                ideal_seconds_saved=saved,
                ignoring_checks_pct=project(net.n, phase, 1 - skipped / data["step_wall"])["change_pct"],
                allow_edge_changes_pct=project(net.n, phase, 1 - moving / data["step_wall"])["change_pct"],
                screened_ideal_pct=project(net.n, phase, 1 - saved / data["step_wall"])["change_pct"],
            )
            rows.append(summary)
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--sample", nargs=2, action="append", required=True)
    a = p.parse_args()
    results = []
    for desc, folder in a.sample:
        result = costs(Path(folder), load(desc))
        results.extend(result)
        write(a.output, results)
        print(
            folder,
            [
                (r["mode"], r["ratio"], r["passed"], r["blocks"], round(r["screened_ideal_pct"], 2))
                for r in result
            ],
            flush=True,
        )
