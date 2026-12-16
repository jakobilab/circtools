import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from adjustText import adjust_text

# Helper for top circle/gene plots
def plot_ranked_bars(
    pdf,
    all_circrna_data,
    data_key,
    label_key,
    value_key,
    title,
    xlabel,
    percentage_total_key=None,
    unannotated_key=None
):
    n_samples = len(all_circrna_data)
    fig, axes = plt.subplots(
        n_samples, 1, figsize=(11, max(5, 4.5 * n_samples))
    )
    axes = np.atleast_1d(axes)
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    for i, (sample_name, data) in enumerate(all_circrna_data.items()):
        ax = axes[i]
        records = data[data_key]
        labels = [str(row[label_key]) for row in records]
        counts = [row[value_key] for row in records]

        if "summary" in data:
            total = data["summary"].get(percentage_total_key, 0)
        else:
            total = data.get(percentage_total_key, 0)

        ax.set_title(sample_name, loc="left", fontsize=11)
        if unannotated_key is not None:
            excluded = data[unannotated_key]
            excluded_pct = excluded / total * 100 if total > 0 else 0
            ax.text(
                0.99, 1.015,
                f"Unannotated (.): {excluded:,} ({excluded_pct:.1f}%)",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=8
            )

        if not counts:
            ax.text(
                0.5, 0.5, "No annotated candidates found",
                ha="center", va="center", transform=ax.transAxes
            )
            continue

        positions = np.arange(len(records))
        bars = ax.barh(
            positions, counts,
            color=colors[i % len(colors)], edgecolor="black", linewidth=0.8
        )
        ax.set_yticks(positions)
        ax.set_yticklabels(labels)
        ax.invert_yaxis()

        for bar, count in zip(bars, counts):
            annotation = f"{count:,}"
            if percentage_total_key is not None:
                percentage = count / total * 100 if total > 0 else 0
                annotation += f" ({percentage:.1f}%)"
            ax.annotate(
                annotation,
                xy=(bar.get_width(), bar.get_y() + bar.get_height() / 2),
                xytext=(5, 0), textcoords="offset points", va="center", fontsize=8
            )

        ax.set_xlim(0, max(counts) * 1.45 if max(counts) > 0 else 1)
        ax.set_xlabel(xlabel)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.suptitle(title, fontsize=13)
    fig.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)




def plot_top_circrnas(pdf, all_circrna_data):

    plot_ranked_bars(
        pdf=pdf,
        all_circrna_data=all_circrna_data,
        data_key="top_candidates",
        label_key="internal_circRNA_name",
        value_key="BSJ_reads",
        title="Top 10 circRNA candidates by BSJ support",
        xlabel="Supporting BSJ reads",
        percentage_total_key="total_bsj_support",
        unannotated_key="unnamed_candidate_support"
    )


def plot_top_genes(pdf, all_circrna_data):

    plot_ranked_bars(
        pdf=pdf,
        all_circrna_data=all_circrna_data,
        data_key="top_genes_by_bsj",
        label_key="gene",
        value_key="total_bsj_support",
        title="Top 10 circRNA-associated genes",
        xlabel="Total BSJ read support",
        percentage_total_key="total_bsj_support",
        unannotated_key="unannotated_gene_support"
    )


def plot_top_multiround(pdf, all_multiround_data):

    plot_ranked_bars(
        pdf=pdf,
        all_circrna_data=all_multiround_data,
        data_key="top_candidates",
        label_key="gene",
        value_key="count",
        title="Top 10 potential multi-round circRNA entries",
        xlabel="Potential multi-round circRNA read count",
        percentage_total_key="total_count",
        unannotated_key="unannotated_count"
    )


def plot_read_classification(pdf, all_metrics):

    samples = list(all_metrics.values())
    categories = list(samples[0]["read_classification"].keys())

    fig, ax = plt.subplots(figsize=(12, max(6, len(samples) * 1.5)))

    y = np.arange(len(categories))
    bar_height = 0.8 / len(samples)

    max_count = max(
        count
        for metrics in samples
        for count in metrics["read_classification"].values()
    )

    for i, (sample_name, metrics) in enumerate(all_metrics.items()):

        counts = [
            metrics["read_classification"][category]
            for category in categories
        ]

        filtered_reads = metrics["filtered_reads"]

        positions = y - 0.4 + bar_height * (i + 0.5)

        bars = ax.barh(
            positions,
            counts,
            height=bar_height,
            label=sample_name
        )

        for bar, count in zip(bars, counts):
            percentage = (
            count / filtered_reads * 100
            if filtered_reads > 0 else 0
        )

            ax.text(
                bar.get_width() + max_count * 0.015,
                bar.get_y() + bar.get_height() / 2,
                f"{count:,} ({percentage:.1f}%)",
                va="center",
                fontsize=8
            )

    ax.set_yticks(y)
    ax.set_yticklabels(categories)
    ax.invert_yaxis()

    ax.set_xlim(0, max(max_count * 1.4, 1))

    ax.set_xlabel("Number of unique reads")
    ax.set_title("Read classification")
    ax.legend()

    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def plot_filtering_retention(pdf, all_metrics):

    sample_names = list(all_metrics.keys())
    samples = list(all_metrics.values())

    raw_reads = [m["raw_reads"] for m in samples]
    filtered_reads = [m["filtered_reads"] for m in samples]
    retention = [m["filtering_retention"] * 100 for m in samples]

    x = np.arange(len(sample_names))
    width = 0.35

    fig, ax = plt.subplots(
        figsize=(max(9, len(samples) * 2), 5)
    )

    raw_bars = ax.bar(
        x - width / 2,
        raw_reads,
        width,
        label="Raw reads",
        color="#F4A582"
    )

    filtered_bars = ax.bar(
        x + width / 2,
        filtered_reads,
        width,
        label="Filtered reads",
        color="#2DBDB6"
    )

    ax.bar_label(raw_bars, fmt="%.0f", padding=3)
    ax.bar_label(filtered_bars, fmt="%.0f", padding=3)

    ax.set_xticks(x)
    ax.set_xticklabels(sample_names)

    ax.set_ylabel("Number of reads")
    ax.set_title("Read filtering")
    ax.legend()

    ax.set_ylim(0, max(raw_reads) * 1.2)

    for i, percentage in enumerate(retention):
        ax.text(
            x[i],
            max(raw_reads[i], filtered_reads[i]) * 1.1,
            f"{percentage:.1f}% retained",
            ha="center"
        )

    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def plot_read_histogram(
    pdf,
    all_metrics,
    all_read_distributions,
    count_key,
    bin_width,
    xlabel,
    title,
    threshold_key,
    xlim=None,
    xscale="linear"
):

    fig, ax = plt.subplots(figsize=(10, 5.5))

    # For zooms, allocate only the bins visible in the requested range.
    # Otherwise, include the entire observed distribution.
    if xlim is not None:
        max_display_bin = max(0, int(np.ceil(xlim / bin_width)) - 1)
    else:
        max_display_bin = max(
            max(data[count_key], default=0)
            for data in all_read_distributions.values()
        )

    edges = np.arange(max_display_bin + 2) * bin_width

    thresholds = {}
    max_visible_percentage = 0

    for sample_name, data in all_read_distributions.items():

        counts = np.array([
            data[count_key].get(i, 0)
            for i in range(max_display_bin + 1)
        ])

        percentages = counts / data["total_reads"] * 100

        bars = ax.stairs(
            percentages,
            edges,
            label=sample_name,
            linewidth=1.5
        )

        # Find the highest visible histogram bin
        if xlim is not None:
            visible_bins = max(1, int(np.ceil(xlim / bin_width)))

            max_visible_percentage = max(
                max_visible_percentage,
                percentages[:visible_bins].max()
            )

        # Retrieve NanoFilt filtering threshold
        threshold = all_metrics[sample_name][
            "nanofilt_thresholds"
        ][threshold_key]

        if threshold is not None:
            thresholds[sample_name] = (
                threshold,
                bars.get_edgecolor()
            )

    # Draw filtering threshold lines
    unique_thresholds = {
        value for value, color in thresholds.values()
    }

    if len(unique_thresholds) == 1:
        threshold = next(iter(unique_thresholds))

        ax.axvline(
            threshold,
            color="black",
            linestyle="--",
            label=f"NanoFilt threshold: {threshold:g}"
        )

    elif len(unique_thresholds) > 1:
        for sample_name, (threshold, color) in thresholds.items():

            ax.axvline(
                threshold,
                color=color,
                linestyle="--",
                alpha=0.6,
                label=f"{sample_name} threshold: {threshold:g}"
            )

    if len(thresholds) < len(all_read_distributions):
        print(
            f"Warning: Some NanoFilt {threshold_key} "
            "thresholds were not found in the logs."
        )

    # Set horizontal limits
    if xlim is not None:
        ax.set_xlim(0, xlim)

        if max_visible_percentage > 0:
            ax.set_ylim(0, max_visible_percentage * 1.15)

    elif xscale == "log":
        ax.set_xlim(1, edges[-1])

    else:
        ax.set_xlim(0, edges[-1])

    ax.set_xscale(xscale)

    ax.set_xlabel(xlabel)
    ax.set_ylabel("Percentage of raw reads (%)")
    ax.set_title(title, loc="left")

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(
        frameon=False,
        fontsize=8,
        loc="upper left",
        bbox_to_anchor=(1.02, 1)
    )

    fig.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def get_zoom_limit(
    all_metrics,
    threshold_key,
    buffer_value,
    fallback
):
    thresholds = []

    for metrics in all_metrics.values():

        threshold = metrics.get(
            "nanofilt_thresholds", {}
        ).get(threshold_key)

        if threshold is not None:
            thresholds.append(threshold)

    if thresholds:
        return max(thresholds) + buffer_value

    return fallback


def plot_exon_support(pdf, all_exon_counts):

    thresholds = [1, 2, 3, 5, 10, 20, 50]

    fig, ax = plt.subplots(figsize=(12, 7))

    texts = []
    point_x = []
    point_y = []

    for sample_name, counts in all_exon_counts.items():

        line, = ax.plot(
            range(len(thresholds)),
            counts,
            marker="o",
            markersize=6,
            linewidth=2,
            label=sample_name
        )

        color = line.get_color()

        for x, count in enumerate(counts):

            if count <= 0:
                continue

            point_x.append(x)
            point_y.append(count)

            texts.append(
                ax.text(
                    x,
                    count,
                    f"{count:,}",
                    fontsize=8,
                    color=color,
                    ha="center",
                    va="center"
                )
            )

    ax.set_xticks(range(len(thresholds)))
    ax.set_xticklabels([f"≥{t}" for t in thresholds])

    ax.set_xlabel("Minimum read support")
    ax.set_ylabel("Number of exon intervals")
    ax.set_title("Detected exons by read support", loc="left")

    ax.set_yscale("log")

    # Provide some extra space for displaced labels
    positive_counts = [
        count
        for counts in all_exon_counts.values()
        for count in counts
        if count > 0
    ]

    if positive_counts:
        ax.set_ylim(
            min(positive_counts) / 2,
            max(positive_counts) * 2
        )

    ax.legend(
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(1.02, 1)
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Finalize the plot layout before adjusting text positions
    fig.tight_layout()
    fig.canvas.draw()

    adjust_text(
        texts,
        x=point_x,
        y=point_y,
        ax=ax,

        # Stronger separation
        force_text=(1.0, 1.5),
        force_static=(0.5, 0.8),
        force_pull=(0.01, 0.01),

        # Increase the space between text labels
        expand=(1.4, 1.8),

        # Allow movement in both directions
        only_move={
            "text": "xy",
            "static": "xy",
            "explode": "xy",
            "pull": "xy"
        },

        # Keep labels within the axes
        ensure_inside_axes=True,

        # Allow more time for optimization
        iter_lim=1000,

        # Connect displaced labels to their points
        min_arrow_len=0,
        arrowprops=dict(
            arrowstyle="-",
            color="gray",
            lw=0.5,
            alpha=0.6
        )
    )

    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def plot_read_length(pdf, all_metrics, all_read_distributions):
    # Full range: 100-bp bins and log x-axis
    plot_read_histogram(
        pdf=pdf,
        all_metrics=all_metrics,
        all_read_distributions=all_read_distributions,
        count_key="length_counts",
        bin_width=100,
        xlabel="Read length (bp, log scale)",
        title="Nanopore read-length distributions",
        threshold_key="min_length",
        xscale="log"
    )

    # Short-read zoom: 20-bp bins, fixed 0–1000 bp range
    plot_read_histogram(
        pdf=pdf,
        all_metrics=all_metrics,
        all_read_distributions=all_read_distributions,
        count_key="length_counts_zoom",
        bin_width=20,
        xlabel="Read length (bp)",
        title="Nanopore read-length distributions (0–1000 bp)",
        threshold_key="min_length",
        xlim=1000
    )



def plot_read_quality(pdf, all_metrics, all_read_distributions):

    # Full read-quality distribution
    plot_read_histogram(
        pdf=pdf,
        all_metrics=all_metrics,
        all_read_distributions=all_read_distributions,
        count_key="quality_counts",
        bin_width=0.5,
        xlabel="Mean read quality (Phred)",
        title="Nanopore read-quality distributions",
        threshold_key="min_quality"
    )

    # Determine zoom range from NanoFilt quality threshold
    zoom_limit = get_zoom_limit(
        all_metrics,
        threshold_key="min_quality",
        buffer_value=5,
        fallback=15
    )

    # Zoomed read-quality distribution
    plot_read_histogram(
        pdf=pdf,
        all_metrics=all_metrics,
        all_read_distributions=all_read_distributions,
        count_key="quality_counts",
        bin_width=0.5,
        xlabel="Mean read quality (Phred)",
        title=f"Nanopore read-quality distributions (0–{zoom_limit:g})",
        threshold_key="min_quality",
        xlim=zoom_limit
    )


def plot_exon_lengths(pdf, all_exon_lengths, normalize=False):

    # Exclude samples without exon-length data
    valid_lengths = {
        sample_name: lengths
        for sample_name, lengths in all_exon_lengths.items()
        if len(lengths) > 0
    }

    if not valid_lengths:
        print("No exon lengths available. Skipping exon-length plots.")
        return

    # Use 10-bp bins across the complete observed range
    max_length = max(
        max(lengths)
        for lengths in valid_lengths.values()
    )

    bin_width = 10
    max_edge = max(
        bin_width,
        np.ceil(max_length / bin_width) * bin_width
    )

    bins = np.arange(0, max_edge + bin_width, bin_width)

    fig, ax = plt.subplots(figsize=(10, 5.5))

    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    for i, (sample_name, lengths) in enumerate(
        valid_lengths.items()
    ):

        counts, edges = np.histogram(lengths, bins=bins)

        if normalize:
            heights = counts / len(lengths) * 100
        else:
            heights = counts

        ax.stairs(
            heights,
            edges,
            label=sample_name,
            color=colors[i % len(colors)],
            linewidth=1.5
        )

    # Logarithmic x-axis, retaining full observed range
    ax.set_xscale("log")
    ax.set_xlim(1, bins[-1])

    ax.set_xlabel("Exon interval length (bp, log)")

    if normalize:
        ax.set_ylabel("Detected exon intervals per 10-bp bin (%)")
        ax.set_title(
            "Exon length distributions — exon-library normalized",
            loc="left"
        )
    else:
        ax.set_ylabel("Number of exon intervals per 10-bp bin")
        ax.set_title(
            "Exon length distributions — absolute counts",
            loc="left"
        )

    ax.legend(frameon=False)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)

def create_qc_report(
    all_metrics,
    output_path,
    all_exon_counts,
    all_read_distributions=None,
    all_exon_lengths=None,
    all_circrna_data=None,
    all_multiround_data=None
):
    with PdfPages(output_path) as pdf:

        # Read classification and filtering
        plot_read_classification(pdf, all_metrics)
        plot_filtering_retention(pdf, all_metrics)

        # Read-length and quality distributions
        if all_read_distributions:
            plot_read_length(
                pdf,
                all_metrics,
                all_read_distributions
            )

            plot_read_quality(
                pdf,
                all_metrics,
                all_read_distributions
            )

        # Top circRNA candidates and genes
        if all_circrna_data:
            plot_top_circrnas(
                pdf,
                all_circrna_data
            )

            plot_top_genes(
                pdf,
                all_circrna_data
            )

        # Potential multi-round circRNAs
        if all_multiround_data:
            plot_top_multiround(
                pdf,
                all_multiround_data
            )

        # Exon support
        plot_exon_support(
            pdf,
            all_exon_counts
        )

        # Exon-length distributions
        if all_exon_lengths:

            # Absolute exon counts
            plot_exon_lengths(
                pdf,
                all_exon_lengths,
                normalize=False
            )

            # Normalized to exon library size
            plot_exon_lengths(
                pdf,
                all_exon_lengths,
                normalize=True
            )