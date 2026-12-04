"""Render complete weighted-operator norms from the two solved CSV tables."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, LogFormatterMathtext

HERE = Path(__file__).resolve().parent


def read_rows(name):
    with (HERE / "data" / name).open(newline="") as source:
        return list(csv.DictReader(source))


def main():
    norms = read_rows("response_operator.csv")
    stress = read_rows("response_precision.csv")
    checks = {(int(row["nx"]), int(row["N"])): float(row["complete_block_norm"])
              for row in stress}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.05))
    fig.subplots_adjust(left=.12, right=.98, bottom=.21, top=.76, wspace=.35)
    labels = (("dt=h", r"$\Delta\tau=h$", "o", "#086875"),
              ("dt=2h^2", r"$\Delta\tau=2h^2$", "s", "#ab431e"))
    for ax, scheme in zip(axes, ("upwind", "central")):
        for path, label, marker, color in labels:
            rows = sorted((r for r in norms if r["scheme"] == scheme and r["path"] == path),
                          key=lambda r: int(r["nx"]))
            nodes = [int(r["nx"]) for r in rows]
            ax.plot(nodes, [float(r["whole_block_norm"]) for r in rows],
                    marker=marker, markersize=4, color=color, label=label)
            for r in rows:
                key = (int(r["nx"]), int(r["N"]))
                if scheme == "upwind" and key in checks:
                    ax.plot(key[0], checks[key], linestyle="none", marker="o",
                            markerfacecolor="none", markeredgecolor="black",
                            markersize=9.5, markeredgewidth=.9, zorder=4)
        ax.set(title=scheme.capitalize() + " temporal flux", xlabel="Spatial nodes")
        ax.set_xticks(sorted({int(r["nx"]) for r in norms}))
        ax.set_xlim(5, 15)
        ax.grid(axis="both", linewidth=.6, alpha=.23)
    axes[0].set_yscale("log")
    axes[0].set_ylabel(r"Weighted operator norm $\|K^{-,+}_\Delta\|_2$")
    axes[0].set_ylim(2e-36, 8e-3)
    axes[0].yaxis.set_major_locator(FixedLocator([10.0**(-i) for i in range(4,36,6)]))
    axes[0].yaxis.set_major_formatter(LogFormatterMathtext(labelOnlyBase=False))
    axes[0].minorticks_off()
    axes[1].set_ylim(.115, .176)
    axes[1].set_yticks([.12, .14, .16])
    axes[1].tick_params(labelleft=True)
    handles, labels = axes[0].get_legend_handles_labels()
    handles.append(Line2D([0], [0], linestyle="none", marker="o", markersize=8,
                         markerfacecolor="none", markeredgecolor="black", markeredgewidth=.9))
    fig.legend(handles, labels+["90-digit solve check"], loc="lower center", ncol=3,
               frameon=False, fontsize=8, bbox_to_anchor=(.53, -.005))
    fig.text(.53, .95, "Observation [0, 1/4]    |    Forcing [3/4, 1]    |    Physical gap 1/2",
             ha="center", va="center", fontsize=9)
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / "weighted_operator_response.pdf",
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
