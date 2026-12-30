"""Plot the mesh and time refinements using the common 384-second endpoints."""

import csv
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, PercentFormatter

STYLE = {
    ("meshbase", 128): ("Standard", "#314B64", "o", 110),
    ("meshbase", 64): ("Half time cap", "#148176", "^", 92),
    ("meshfine", 128): ("Fine mesh", "#685092", "D", 78),
    ("meshfine", 64): ("Joint reference", "#243139", "*", 105),
    ("space", 128): ("Spatial rule", "#C47407", "s", 100),
    ("time", 128): ("Time rule", "#A52948", "+", 80),
    ("both", 128): ("Both rules", "#424949", "x", 48),
}


def plot(source):
    with source.open() as f:
        data = list(csv.DictReader(f))
    mpl.rcParams.update(
        {
            "svg.hashsalt": "stellar-grids",
            "svg.fonttype": "none",
            "font.size": 9,
            "text.color": "#233245",
            "ytick.color": "#405264",
            "xtick.color": "#405264",
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.1))
    fig.subplots_adjust(left=0.1, right=0.97, top=0.80, bottom=0.16, wspace=0.23, hspace=0.46)
    for i, n in enumerate(["128", "204"]):
        for j, (phase, title) in enumerate(
            [("silicon", "25 M☉  ·  silicon burning"), ("hot", "20 M☉  ·  early iron core")]
        ):
            ax = axes[i, j]
            ax.set_title(f"{title}  /  {n} species", loc="left", size=10, pad=8, weight="bold")
            ax.set_axisbelow(True)
            ax.grid(True, color="#dbe2e8", linewidth=0.7)
            rows = [r for r in data if r["n"] == n and r["phase"] == phase]
            assert len(rows) == len(STYLE)
            for r in rows:
                _, color, marker, size = STYLE[(r["strategy"], int(r["cap"]))]
                ax.scatter(
                    float(r["heating_rel_l1"]),
                    float(r["step_cpu"]),
                    s=size,
                    color=color,
                    marker=marker,
                    linewidths=1.5 if marker in ("+", "x") else 0,
                )
            ax.spines[:].set_visible(False)
            ax.xaxis.set_major_locator(MaxNLocator(5))
            ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=1 if j == 0 else 0))
            ax.yaxis.set_major_locator(MaxNLocator(5))
            ax.margins(0.09, 0.15)
            if not j:
                ax.set_ylabel("CPU seconds")
    fig.text(0.06, 0.948, "Computational cost and uncertainty in nuclear heating", size=15, weight="bold")
    fig.text(
        0.06,
        0.911,
        "Each point advances the same star by 384 s. The joint refinement defines zero difference.",
        size=10,
    )
    handles = [
        Line2D([], [], color=c, marker=m, linestyle="None", markersize=8, label=k)
        for k, c, m, _ in STYLE.values()
    ]
    fig.legend(
        handles=handles,
        ncol=7,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.892),
        columnspacing=1.3,
        handletextpad=0.15,
        fontsize=9,
    )
    fig.text(
        0.53,
        0.088,
        "Absolute heating differences integrated over mass, relative to the refined profile",
        ha="center",
        size=10,
    )
    fig.text(
        0.06,
        0.027,
        "Crosses can overlap their controls when the additional time limit never activates. CPU times include retries.",
        size=9,
    )
    fig.savefig(source.with_suffix(".svg"), metadata={"Date": None})
    svg = source.with_suffix(".svg")
    svg.write_text("".join(line.rstrip() + "\n" for line in svg.read_text().splitlines()))
    plt.close(fig)


if __name__ == "__main__":
    plot(Path(sys.argv[1]))
