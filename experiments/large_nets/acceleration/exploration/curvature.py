"""Keep the pointwise failure trace alongside the alternative weighted estimate."""

import sys
from pathlib import Path
from report import write


def trace(folder):
    records = [r.split() for r in (folder / "log").read_text().splitlines()]
    worst = {r[1]: r[2:] for r in records if r and r[0] == "WORST"}
    for r in records:
        if not r or r[0] != "CURVATURE":
            continue
        _, model, error, proposal, revised = r
        zone, component, mass, dm, peak, mean = worst[model]
        yield dict(
            model=model,
            zone=zone,
            component=component,
            mass=mass,
            dm=dm,
            max_rate_change=peak,
            mass_mean=mean,
            control=error,
            proposed=proposal,
            revised=revised,
        )


if __name__ == "__main__":
    write(Path(sys.argv[2]), list(trace(Path(sys.argv[1]))))
