"""Recreate Figure 4 (or S1 with --scenario 1) from the outputs of run_simulation.py.

Usage (from the repo root):
    python simulations/plot_figure4.py
    python simulations/plot_figure4.py --scenario 1

Writes simulations/figures/figure4_replication.png (or figureS1_replication.png).
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

HERE = Path(__file__).resolve().parent
OUTPUT_DIR = HERE / "output"
FIGURE_DIR = HERE / "figures"

# Colors from the authors' notebook
METHOD_COLORS = {"True": "#376597", "TMLE": "#556246", "Std": "#928F6B", "IPW": "#CCAF69", "Naive": "#8F5144"}
DRUG_COLORS = {"k_1": "#972D15", "k_2": "#02401B", "k_0": "#B3B3B3", "None": "#4D4D4D"}
FLOW_COLORS = {"k_1": "#972D15", "k_2": "#02401B", "None": "#B3B3B3"}

# Patient groups (by mutations), bottom to top, and the drug r(C) each one gets
GROUPS = ["C1", "C1-C2", "C2", "None"]
GROUP_DRUG = {"C1": "k_1", "C1-C2": "k_1", "C2": "k_2", "None": "None"}
DRUG_LABELS = {"k_0": "$k^0$", "k_1": "$k^1_1$", "k_2": "$k^1_2$", "None": "None"}


def style_axis(ax):
    """Approximate ggpubr::theme_pubclean: dotted horizontal grid, no frame."""
    ax.grid(axis="y", linestyle=":", color="0.6", linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="both", labelsize=8, length=2)


def colored_boxplot(ax, data, positions, colors, horizontal=False, width=0.5, alphas=None):
    bp = ax.boxplot(data, positions=positions, widths=width, patch_artist=True,
                    orientation="horizontal" if horizontal else "vertical",
                    medianprops=dict(color="black", linewidth=1),
                    flierprops=dict(marker="o", markersize=2.5, markerfacecolor="0.2",
                                    markeredgecolor="0.2", alpha=0.6))
    alphas = alphas or [1.0] * len(data)
    for patch, color, alpha in zip(bp["boxes"], colors, alphas):
        patch.set_facecolor(to_rgba(color, alpha))
        patch.set_edgecolor("0.15")
    return bp


# --------------------------------------------------------------------------- #
# Panel A: the simulated super-population
# --------------------------------------------------------------------------- #
def patient_group(df):
    return np.select([(df.C_1 == 1) & (df.C_2 == 0), (df.C_1 == 1) & (df.C_2 == 1), (df.C_2 == 1)],
                     ["C1", "C1-C2", "C2"], default="None")


def plot_panel_a(axes, sp):
    sp = sp.assign(group=patient_group(sp))
    props = sp.group.value_counts(normalize=True).reindex(GROUPS)
    bottoms = props.cumsum() - props
    centers = bottoms + props / 2

    # A1: mutation combinations stacked by number of patients
    ax = axes[0]
    for g in GROUPS:
        for x, gene in enumerate(("C1", "C2")):
            mutated = gene in g.split("-")
            color = DRUG_COLORS[GROUP_DRUG[g]]
            ax.add_patch(Rectangle((x - 0.5, bottoms[g]), 1, props[g], facecolor=to_rgba(color, 1 if mutated else 0.2),
                                   edgecolor="white", linewidth=1))
            if mutated:
                ax.text(x, centers[g], gene, color="white", ha="center", va="center", fontsize=7, fontweight="bold")
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(0, 1)
    ax.set_xticks([0, 1], ["C1", "C2"])
    ax.set_yticks(np.linspace(0, 1, 6), ["0", "2k", "4k", "6k", "8k", "10k"])
    ax.set_ylabel("Number of patients and\ncombinations of mutations", fontsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(labelsize=7)

    # A2-A5: response to each drug, by group
    outcome_panels = [
        ("Y_0", "$Y(0,k^0)$", lambda g: ("0.5", 0.2)),
        ("Y_1", "$Y(1,k^1_1)$", lambda g: ("0.5", 1 if "C1" in g.split("-") else 0.2)),
        ("Y_2", "$Y(1,k^1_2)$", lambda g: ("0.5", 1 if "C2" in g.split("-") else 0.2)),
        ("Y_PM", "$Y(1,r(C))$", lambda g: (DRUG_COLORS[GROUP_DRUG[g]], 1)),
    ]
    for ax, (col, label, fill) in zip(axes[1:5], outcome_panels):
        groups = [g for g in GROUPS if not (col == "Y_PM" and g == "None")]
        fills = [fill(g) for g in groups]
        colored_boxplot(ax, [sp.loc[sp.group == g, col] for g in groups], positions=[centers[g] for g in groups],
                        colors=[f[0] for f in fills], alphas=[f[1] for f in fills], horizontal=True, width=0.07)
        ax.set_ylim(0, 1)
        ax.set_yticks([])
        ax.set_xlabel(label, fontsize=9)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.tick_params(labelsize=7)

    plot_alluvial(axes[5], sp, props)


def plot_alluvial(ax, sp, props):
    """Groups -> recommended drug r(C) -> observed drug K, sized by number of patients."""
    sp = sp.assign(rC=sp.group.map(GROUP_DRUG), K_obs=np.where(sp.K_PM == "None", "None", sp.K))
    n = len(sp)
    axes_strata = [GROUPS, ["k_1", "k_2", "None"], ["k_1", "k_2", "k_0", "None"]]  # bottom to top
    columns = ["group", "rC", "K_obs"]
    flows = sp.groupby(columns).size().div(n).reset_index(name="size")

    stratum_size = [flows.groupby(c)["size"].sum().reindex(s) for c, s in zip(columns, axes_strata)]
    stratum_bottom = [sz.cumsum() - sz for sz in stratum_size]
    gap = 0.02
    offsets = [pd.Series(np.arange(len(s)) * gap, index=s) for s in axes_strata]
    scale = 1 / (1 + gap * 3)

    # Lode positions: within each stratum, order flows by their strata on the other axes
    rank = [{s: i for i, s in enumerate(strata)} for strata in axes_strata]
    lode_bottom = np.zeros((len(flows), 3))
    for a, col in enumerate(columns):
        others = [o for o in (a - 1, a + 1, a - 2, a + 2) if 0 <= o < 3]
        for stratum, sub in flows.groupby(col):
            order = sorted(sub.index, key=lambda i: tuple(rank[o][flows.loc[i, columns[o]]] for o in others))
            y = stratum_bottom[a][stratum]
            for i in order:
                lode_bottom[i, a] = (y + offsets[a][stratum]) * scale
                y += flows.loc[i, "size"]

    half = 1 / 6
    t = np.linspace(0, 1, 50)
    smooth = 3 * t ** 2 - 2 * t ** 3
    for i, flow in flows.iterrows():
        h = flow["size"] * scale
        for a in range(2):
            x = np.linspace(a + half, a + 1 - half, 50)
            lo = lode_bottom[i, a] + (lode_bottom[i, a + 1] - lode_bottom[i, a]) * smooth
            ax.fill_between(x, lo, lo + h, color=FLOW_COLORS[flow["rC"]], alpha=0.5, linewidth=0)

    for a, strata in enumerate(axes_strata):
        for s in strata:
            y0 = (stratum_bottom[a][s] + offsets[a][s]) * scale
            h = stratum_size[a][s] * scale
            ax.add_patch(Rectangle((a - half, y0), 2 * half, h, facecolor="white", edgecolor="black", linewidth=0.8))
            label = f"{props[s] * 100:.1f}%" if a == 0 else DRUG_LABELS[s]
            ax.text(a, y0 + h / 2, label, ha="center", va="center", fontsize=7)

    ax.set_xlim(-0.2, 2.2)
    ax.set_ylim(0, 1)
    ax.set_xticks([0, 1, 2], ["% patients", "r(C)", "K"])
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(labelsize=8)


# --------------------------------------------------------------------------- #
# Panels B-D: estimates, deviations, and MAE for each causal effect
# --------------------------------------------------------------------------- #
def plot_effect_row(axes, estimates, ce, truth):
    sub = "$_" + ce[-1] + "$"
    methods = ["True", "TMLE", "Std", "IPW", "Naive"]

    ax = axes[0]
    colored_boxplot(ax, [estimates[f"{ce}_{m}"] for m in methods], positions=range(5),
                    colors=[METHOD_COLORS[m] for m in methods], width=0.45)
    ax.axhline(truth, color="black", linestyle="--", linewidth=1)
    ax.set_xticks(range(5), methods)
    ax.set_ylabel("Estimate", fontsize=9)
    ax.set_title(f"CE{sub} distributions", fontsize=9, fontweight="bold", loc="left")
    style_axis(ax)

    methods = methods[1:]
    deviations = [estimates[f"{ce}_{m}"] - estimates[f"{ce}_True"] for m in methods]
    ax = axes[1]
    colored_boxplot(ax, deviations, positions=range(4), colors=[METHOD_COLORS[m] for m in methods], width=0.45)
    ax.set_xticks(range(4), methods)
    ax.set_ylabel("Deviation value", fontsize=9)
    ax.set_title(f"CE{sub} deviations", fontsize=9, fontweight="bold", loc="left")
    style_axis(ax)

    maes = [np.mean(np.abs(d)) for d in deviations]
    ax = axes[2]
    ax.bar(range(4), maes, width=0.8, color=[METHOD_COLORS[m] for m in methods])
    for x, v in enumerate(maes):
        ax.text(x, 0.5 * min(maes), f"{v:.2f}", color="white", ha="center", va="center", fontsize=9, fontweight="bold")
    ax.set_xticks(range(4), methods)
    ax.set_ylabel("MAE", fontsize=9)
    ax.set_title(f"CE{sub} deviations scores", fontsize=9, fontweight="bold", loc="left")
    style_axis(ax)


def make_figure(scenario=2):
    sp = pd.read_csv(OUTPUT_DIR / f"super_population_scenario{scenario}.csv", keep_default_na=False,
                     na_values=[""])
    truth = pd.read_csv(OUTPUT_DIR / f"true_effects_scenario{scenario}.csv").iloc[0]
    estimates = pd.read_csv(OUTPUT_DIR / f"cohort_estimates_scenario{scenario}.csv")

    fig = plt.figure(figsize=(12, 11))
    top, bottom = fig.subfigures(2, 1, height_ratios=[1, 2.3], hspace=0.02)

    axes_a = top.subplots(1, 6, gridspec_kw=dict(width_ratios=[2, 3, 3, 3, 3, 8], wspace=0.15))
    plot_panel_a(axes_a, sp)
    top.legend(handles=[Patch(color=FLOW_COLORS[k], label=DRUG_LABELS[d]) for k, d in
                        (("None", "k_0"), ("k_1", "k_1"), ("k_2", "k_2"))],
               title="r(C):", loc="upper center", ncol=3, frameon=False, fontsize=8,
               title_fontproperties=dict(weight="bold", size=9), alignment="left",
               bbox_to_anchor=(0.62, 1.02))
    top.text(0.01, 0.97, "A", fontsize=14, fontweight="bold", va="top")
    top.subplots_adjust(left=0.08, right=0.98, top=0.86, bottom=0.2)

    rows = bottom.subfigures(3, 1)
    for row_fig, ce, letter in zip(rows, ("CE1", "CE2", "CE3"), "BCD"):
        axes = row_fig.subplots(1, 4, gridspec_kw=dict(width_ratios=[5, 4, 5, 1.6], wspace=0.4))
        plot_effect_row(axes[:3], estimates, ce, truth[ce])
        axes[3].axis("off")
        row_fig.text(0.01, 0.97, letter, fontsize=14, fontweight="bold", va="top")
        row_fig.subplots_adjust(left=0.08, right=0.98, top=0.86, bottom=0.12)

    legend_ax = rows[1].axes[3]
    legend_ax.legend(handles=[Line2D([], [], color="black", linestyle="--", label="True effect\nin super-\npopulation")],
                     title="Reference", loc="lower left", bbox_to_anchor=(0, 0.75), frameon=False, fontsize=8,
                     title_fontproperties=dict(weight="bold", size=9), alignment="left")
    rows[2].axes[3].legend(handles=[Patch(color=METHOD_COLORS[m], label=m) for m in ("TMLE", "Std", "IPW", "Naive")],
                           title="Method", loc="upper left", bbox_to_anchor=(0, 1.6), frameon=False, fontsize=8,
                           title_fontproperties=dict(weight="bold", size=9), alignment="left")

    FIGURE_DIR.mkdir(exist_ok=True)
    name = "figure4_replication.png" if scenario == 2 else "figureS1_replication.png"
    path = FIGURE_DIR / name
    fig.savefig(path, dpi=200)
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--scenario", type=int, choices=(1, 2), default=2)
    print(f"Saved {make_figure(parser.parse_args().scenario)}")
