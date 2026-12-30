"""Plot the measured solve cost per zone. Slopes describe these four networks only."""

import argparse
import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter, ScalarFormatter


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, nargs="?", default=Path(__file__).parent / "results/scaling.csv")
    datafile = parser.parse_args().data
    with datafile.open() as f:
        rows = list(csv.DictReader(f))
    cases = {(r["model_sha256"], r["model"], r["zones"]) for r in rows}
    if len(cases) != 1:
        raise ValueError("Use one checkpoint and fixed zone count")
    _, model, zones = cases.pop()
    styles = [
        ("cyclic", "BCYCLIC", "#42526a", "o"),
        ("umfpack", "UMFPACK", "#98523b", "s"),
        ("klu", "KLU", "#be7c17", "^"),
        ("thomas", "Thomas", "#8063a9", "D"),
        ("schur", "Block Schur", "#007569", "o"),
    ]
    mpl.rcParams.update(
        {
            "svg.fonttype": "none",
            "svg.hashsalt": "MESA",
            "font.size": 10,
            "text.color": "#213244",
            "axes.labelcolor": "#213244",
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 5.4))
    fig.subplots_adjust(left=0.082, bottom=0.19, top=0.78, right=0.975, wspace=0.23)
    fig.text(0.036, 0.91, "Cost of solving the same stellar equations", weight="bold", fontsize=17)
    fig.text(
        0.036,
        0.85,
        f"Post-carbon restart  ·  model {model}  ·  {int(zones):,} zones  ·  median of three solves per network",
    )
    for ax, threads, title in zip(
        axes, (1, 20), ("CPU time, one thread", "Wall time, 20 threads"), strict=True
    ):
        ax.set_title(title, loc="left", fontsize=12, weight="bold")
        for name, label, color, marker in styles:
            data = sorted(
                (
                    int(r["species"]),
                    float(r["us_per_zone"]) if threads == 1 else 1e6 * float(r["wall"]) / int(zones),
                )
                for r in rows
                if r["method"] == name and int(r["threads"]) == threads
            )
            if not data and threads == 20:
                continue
            x, y = np.array(data).T
            if list(x) != [22, 80, 128, 204]:
                raise ValueError(f"Missing data for {name} at {threads} threads")
            if threads == 1:
                slope = np.polyfit(np.log(x), np.log(y), 1)[0]
                print(f"{name}  {slope:.3f}")
                label += f"  ({slope:.2f})"
            ax.loglog(
                x,
                y,
                color=color,
                marker=marker,
                linewidth=2.5 if name == "schur" else 1.6,
                markersize=6,
                markeredgecolor="white",
                markeredgewidth=0.8,
                label=label,
            )
        ax.set(xlabel="Number of isotopes", ylabel="µs per zone", xlim=(19, 238))
        ax.set_xticks(x)
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.tick_params(which="both", length=0, pad=5)
        ax.grid(True, color="#dde3e7")
        ax.spines[:].set_visible(False)
        ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="none", fontsize=8.5)
    fig.text(
        0.036,
        0.047,
        "Numbers in parentheses are fitted log–log slopes. Times exclude stellar evolution and the independent residual check.",
        fontsize=9,
    )
    fig.savefig(datafile.with_suffix(".svg"), metadata={"Date": None})


if __name__ == "__main__":
    main()
