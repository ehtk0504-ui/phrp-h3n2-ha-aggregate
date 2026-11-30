"""Draw aggregate summary plots from the release tables."""

from pathlib import Path
import argparse

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from verify import read_table, verify_summaries

BASE = "#1f77b4"
SPECIALIZED = "#ff7f0e"


def numbers(rows, key):
    return [float(row[key]) for row in rows]


def bar(ax, rows, field, labels, *, low=None, high=None, color=BASE):
    values = numbers(rows, field)
    errors = None
    if low is not None:
        errors = [[value - bound for value, bound in zip(values, numbers(rows, low))],
                  [bound - value for value, bound in zip(values, numbers(rows, high))]]
    ax.bar(labels, values, yerr=errors, color=color, capsize=3)
    ax.tick_params(axis="x", labelrotation=25)


def grouped(ax, labels, series):
    for offset, (name, values, color, intervals) in zip((-.18, .18), series):
        positions = [index + offset for index in range(len(labels))]
        errors = None
        if intervals is not None:
            errors = [[value - low for value, (low, _) in zip(values, intervals)],
                      [high - value for value, (_, high) in zip(values, intervals)]]
        ax.bar(positions, values, width=.34, color=color, label=name, yerr=errors, capsize=3)
    ax.set_xticks(range(len(labels)), labels)
    ax.legend(frameon=False, fontsize=8)


def page(pdf, title):
    fig, axes = plt.subplots(2, 2, figsize=(10, 8), layout="constrained")
    fig.suptitle(title)
    return fig, axes.ravel()


def save(pdf, fig):
    pdf.savefig(fig)
    plt.close(fig)


def render(output):
    verify_summaries()
    with PdfPages(output) as pdf:
        fig, ax = page(pdf, "Figure 1 summaries · base model and natural alignment")
        regions = read_table("figure1_regions")
        labels = [row["region"].replace("_", " ") for row in regions]
        bar(ax[0], regions, "mean_relative_grammaticality", labels)
        ax[0].set(ylabel="Mean relative grammaticality")
        bar(ax[1], regions, "mean_semantic_change", labels)
        ax[1].set(ylabel="Mean semantic change")
        groups = read_table("figure1_quadrants")
        bar(ax[2], groups, "n_positions", ["I", "II", "III", "IV"])
        ax[2].set(xlabel="Quadrant", ylabel="Positions")
        alignment = read_table("alignment_agreement")
        grouped(ax[3], ["All pairs", "Observed pairs", "Variable sites", "Ten-record cutoff"], [
            ("Base", numbers(alignment, "base_650m"), BASE, None),
            ("Specialized", numbers(alignment, "h3_specialized_650m"), SPECIALIZED, None),
        ])
        ax[3].set(ylabel="Spearman rho for pairs or match proportion for sites")
        ax[3].tick_params(axis="x", labelrotation=20)
        save(pdf, fig)

        fig, ax = page(pdf, "Figure 2 summaries · historical backgrounds")
        rows = read_table("figure2_movement")
        adjacent = [row for row in rows if row["comparison_type"] == "Adjacent"]
        anchored = [row for row in rows if row["comparison_type"] == "Anchored to HK68"]
        for panel, data, x in [(ax[0], adjacent, range(1, 6)),
                               (ax[1], anchored, numbers(anchored, "sequence_differences"))]:
            panel.plot(x, numbers(data, "median_absolute_change_nats"), "o-", label="Median")
            panel.plot(x, numbers(data, "p95_absolute_change_nats"), "o-", label="95th percentile")
            panel.set(ylabel="Absolute score change (nats)")
            panel.legend(frameon=False)
        ax[0].set_xticks(range(1, 6), [row["background_pair"] for row in adjacent], rotation=25)
        ax[1].set(xlabel="Differences from Hong Kong/1968")
        changes = read_table("figure2_compatibility")
        bar(ax[2], changes, "mean_nats", ["Historical", "Controls", "Difference"],
            low="ci_lower", high="ci_upper")
        ax[2].set(ylabel="Compatibility change (nats)")
        traces = read_table("figure2_trajectory_medians")
        offsets = numbers(traces, "sample_offset")
        ax[3].plot(offsets, numbers(traces, "median_historical_nats"), "o-", label="Historical")
        ax[3].plot(offsets, numbers(traces, "median_control_nats"), "o-", label="Controls")
        ax[3].set(xlabel="Sample offset", ylabel="Median compatibility (nats)")
        ax[3].legend(frameon=False)
        save(pdf, fig)

        fig, ax = page(pdf, "Figure 3 summaries · experimental benchmarks")
        assays = read_table("figure3a_4b_assays")
        names = ["Cell entry", "Acid stability", "Serum escape", "Log preference", "Raw preference"]
        bar(ax[0], assays, "base_rho", names, low="base_ci_lower", high="base_ci_upper")
        ax[0].scatter(range(5), numbers(assays, "mean_replicate_pearson_r"),
                      marker="D", facecolors="white", edgecolors="black", label="Replicates (Pearson r)")
        ax[0].set(ylabel="Correlation")
        ax[0].legend(frameon=False, fontsize=8)
        backgrounds = read_table("figure3b_backgrounds")
        bar(ax[1], backgrounds, "base_rho", [row["background"] for row in backgrounds],
            low="ci_lower", high="ci_upper")
        ax[1].set(ylabel="Spearman rho (joint vs preference)")
        haplotypes = read_table("figure3c_haplotypes")
        orders = numbers(haplotypes, "substitutions")
        ax[2].plot(orders, numbers(haplotypes, "median_joint_rho"), "o-", label="Joint")
        ax[2].plot(orders, numbers(haplotypes, "median_additive_rho"), "o--", label="Additive")
        counts = ax[2].twinx()
        counts.plot(orders, numbers(haplotypes, "median_n_per_background"), "s:", color="#855c32")
        counts.set(ylabel="Median n per background")
        ax[2].set(xlabel="Substitutions in haplotype", ylabel="Median Spearman rho")
        ax[2].legend(frameon=False)
        epistasis = read_table("figure3d_4d_epistasis")
        bar(ax[3], epistasis, "base_rho", [row["background"] for row in epistasis],
            low="base_ci_lower_figure3d", high="base_ci_upper_figure3d")
        ax[3].axhline(0, color="#555555", lw=.8)
        ax[3].set(ylabel="Spearman rho (base-model epistasis)")
        save(pdf, fig)

        fig, ax = page(pdf, "Figure 4 summaries · comparing the two models")
        gaps = read_table("figure4a_historical_gap")
        for panel in ax[1:]:
            panel.axhline(0, color="#555555", lw=.8)
            panel.set(ylabel="Spearman rho")
        gap_series = []
        for model, color in zip(("Base 650M", "H3-specialized 650M"), (BASE, SPECIALIZED)):
            rows = [row for row in gaps if row["model"] == model]
            gap_series.append((model, numbers(rows, "mean_nats"), color,
                               list(zip(numbers(rows, "ci_lower"), numbers(rows, "ci_upper")))))
        grouped(ax[0], ["All controls", "Codon-accessible controls"], gap_series)
        ax[0].set(ylabel="Historical minus control (nats)")
        grouped(ax[1], names, [
            ("Base", numbers(assays, "base_rho"), BASE,
             list(zip(numbers(assays, "base_ci_lower"), numbers(assays, "base_ci_upper")))),
            ("Specialized", numbers(assays, "h3_rho"), SPECIALIZED,
             list(zip(numbers(assays, "h3_ci_lower"), numbers(assays, "h3_ci_upper")))),
        ])
        ax[1].tick_params(axis="x", labelrotation=25)
        strata = read_table("figure4c_cell_entry")
        grouped(ax[2], [row["alignment_frequency_group"] for row in strata], [
            ("Base", numbers(strata, "base_rho"), BASE, None),
            ("Specialized", numbers(strata, "h3_rho"), SPECIALIZED, None),
        ])
        ax[2].set(xlabel="Sampled alignment frequency group")
        grouped(ax[3], [row["background"] for row in epistasis], [
            ("Base", numbers(epistasis, "base_rho"), BASE, None),
            ("Specialized", numbers(epistasis, "h3_rho_figure4d"), SPECIALIZED, None),
        ])
        ax[3].set(xlabel="Epistasis benchmark background")
        save(pdf, fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Path for the four-page PDF")
    args = parser.parse_args()
    render(args.output)
    print(args.output.resolve())
