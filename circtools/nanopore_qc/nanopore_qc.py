#!/usr/bin/env python3

import os
import gzip
import json
import math
import numpy as np
import re
import pandas as pd
from collections import Counter
from pathlib import Path
import circ_module.circ_template
from nanopore_qc.plot_qc import create_qc_report

def parse_slurm_log(log_path):
    with open(log_path, "r") as f:
        lines = f.readlines()

    metrics = {}

    categories = [
        "circRNA",
        "linear_1_fragment",
        "ambiguous",
        "Potential_multi-round_circRNA",
        "linear",
        "Not_same_strand"
    ]

    for i, line in enumerate(lines):
        if line.startswith("Sample:"):
            metrics["sample"] = line.split(":", 1)[1].strip()

        elif "Number of raw reads before NanoFilt" in line:
            metrics["raw_reads"] = int(lines[i + 1].strip())

        elif "Number of filtered reads after NanoFilt" in line:
            metrics["filtered_reads"] = int(lines[i + 1].strip())

        elif "The different groups, numbers of unique reads:" in line:
            metrics["read_classification"] = {}

            for category_line in lines[i + 1:i + 7]:
                parts = category_line.split()

                count = int(parts[0])
                category = parts[1]

                if category in categories:
                    metrics["read_classification"][category] = count

    required_metrics = [
        "sample",
        "raw_reads",
        "filtered_reads",
        "read_classification"
    ]

    for metric in required_metrics:
        if metric not in metrics:
            raise ValueError(
                f"Missing {metric} in SLURM log: {log_path}"
            )

    for category in categories:
        if category not in metrics["read_classification"]:
            raise ValueError(
                f"Missing classification {category} in SLURM log: {log_path}"
            )

    return metrics

def calculate_qc_metrics(metrics):
    raw_reads = metrics["raw_reads"]
    filtered_reads = metrics["filtered_reads"]

    if raw_reads == 0 or filtered_reads == 0:
        raise ValueError(
            "Cannot calculate QC metrics with zero reads."
        )

    metrics["filtering_retention"] = filtered_reads / raw_reads

    return metrics

def get_exon_lengths(input_dir):
    matching_files = [
        file_name
        for file_name in os.listdir(input_dir)
        if file_name.endswith(".scan.circRNA.psl.split.merge.flank2.allExons.bed")
    ]

    if len(matching_files) != 1:
        print(
            f"Skipping exon length distribution for {input_dir}: "
            f"found {len(matching_files)} matching allExons BED files."
        )
        return None

    exon_file = os.path.join(input_dir, matching_files[0])

    df = pd.read_csv(exon_file, sep="\t", header=None)

    lengths = (df[2] - df[1]).tolist()

    return lengths

def extract_circrna_metrics(input_dir):
    folder = Path(input_dir)
    files = list(folder.glob("*.circRNA_candidates.annotated.txt"))

    if len(files) != 1:
        raise ValueError(
            f"Expected one circRNA candidate file in {input_dir}, "
            f"but found {len(files)}."
        )

    df = pd.read_csv(files[0], sep="\t")
    required_columns = ["internal_circRNA_name", "gene", "BSJ_reads"]
    for column in required_columns:
        if column not in df.columns:
            raise ValueError(f"Missing column '{column}' in {files[0]}")
    if df.empty:
        raise ValueError(f"No circRNA candidates found in {files[0]}")

    df["BSJ_reads"] = pd.to_numeric(df["BSJ_reads"], errors="raise")
    total_bsj_reads = int(df["BSJ_reads"].sum())

    # Exclude missing / '.' candidate IDs from the ranked candidate plot.
    candidate_names = df["internal_circRNA_name"].astype("string").str.strip()
    valid_candidates = df[candidate_names.notna() & candidate_names.ne(".") & candidate_names.ne("")]
    unnamed_candidate_support = int(total_bsj_reads - valid_candidates["BSJ_reads"].sum())
    top_candidates = (
        valid_candidates.nlargest(10, "BSJ_reads")
        [["internal_circRNA_name", "gene", "BSJ_reads"]]
        .to_dict("records")
    )

    # Exclude missing / '.' gene labels from the ranked gene plot,
    # but preserve their BSJ support for reporting and percentages.
    gene_names = df["gene"].astype("string").str.strip()
    valid_gene_mask = gene_names.notna() & gene_names.ne(".") & gene_names.ne("")
    unannotated_gene_support = int(df.loc[~valid_gene_mask, "BSJ_reads"].sum())
    genes = df.loc[valid_gene_mask].copy()
    genes["gene"] = gene_names.loc[valid_gene_mask]
    gene_support = (
        genes.groupby("gene")["BSJ_reads"]
        .sum()
        .sort_values(ascending=False)
    )
    top_genes_by_bsj = (
        gene_support.head(10)
        .reset_index(name="total_bsj_support")
        .to_dict("records")
    )

    return {
        "summary": {"total_bsj_support": total_bsj_reads},
        "top_candidates": top_candidates,
        "top_genes_by_bsj": top_genes_by_bsj,
        "unnamed_candidate_support": unnamed_candidate_support,
        "unannotated_gene_support": unannotated_gene_support,
    }

def extract_multiround_metrics(input_dir):
    folder = Path(input_dir)
    files = list(folder.glob("*.scan.Potential_multi-round_circRNA.psl.annot.count.txt"))

    if len(files) != 1:
        raise ValueError(
            f"Expected one multi-round circRNA count file in "
            f"{input_dir}, but found {len(files)}."
        )

    # The count file is whitespace-separated and has no header.
    if files[0].stat().st_size == 0:
        return {"top_candidates": [], "total_count": 0, "unannotated_count": 0}

    df = pd.read_csv(files[0], sep=r"\s+", header=None, names=["count", "gene"])
    df["count"] = pd.to_numeric(df["count"], errors="raise")
    total_count = int(df["count"].sum())

    gene_names = df["gene"].astype("string").str.strip()
    valid_mask = gene_names.notna() & gene_names.ne(".") & gene_names.ne("")
    unannotated_count = int(df.loc[~valid_mask, "count"].sum())
    annotated = df.loc[valid_mask].copy()
    annotated["gene"] = gene_names.loc[valid_mask]

    return {
        "top_candidates": annotated.nlargest(10, "count").to_dict("records"),
        "total_count": total_count,
        "unannotated_count": unannotated_count,
    }

def count_exons_by_support(input_dir):

    thresholds = [1, 2, 3, 5, 10, 20, 50]

    folder = Path(input_dir)

    files = list(
        folder.glob(
            "*.scan.circRNA.psl.split.merge.flank2.allExons.bed"
        )
    )

    if len(files) != 1:
        raise ValueError(
            f"Expected one allExons BED file in {input_dir}, "
            f"but found {len(files)}."
        )

    base_file = files[0]

    counts = []

    for threshold in thresholds:

        if threshold == 1:
            file_path = base_file

        else:
            file_path = base_file.with_name(
                base_file.stem + f".{threshold}reads.bed"
            )

        if not file_path.is_file():
            raise FileNotFoundError(
                f"Missing exon support file: {file_path}"
            )

        with open(file_path) as f:
            count = sum(1 for line in f if line.strip())

        counts.append(count)

    return counts

def parse_nanofilt_thresholds(log_path):
    thresholds = {
        "min_length": None,
        "min_quality": None
    }

    with open(log_path, "r") as f:
        for line in f:
            if "nanofilt" not in line.lower():
                continue

            length_match = re.search(
                r"(?:^|\s)-l\s+(\d+)", line
            )
            quality_match = re.search(
                r"(?:^|\s)-q\s+(\d+(?:\.\d+)?)", line
            )

            if length_match:
                thresholds["min_length"] = int(
                    length_match.group(1)
                )

            if quality_match:
                thresholds["min_quality"] = float(
                    quality_match.group(1)
                )

    return thresholds

def calculate_read_distributions(fastq_path):
    length_counts = Counter()
    length_counts_zoom = Counter()
    quality_counts = Counter()
    total_reads = 0

    # Calculate NanoFilt-compatible mean read Q-scores using error probabilities.
    # Use an ASCII-indexed lookup table for faster processing.
    error_probabilities = np.full(256, np.nan)
    error_probabilities[33:127] = np.power(
        10.0, -np.arange(94) / 10.0
    )
    opener = gzip.open if fastq_path.endswith(".gz") else open

    with opener(fastq_path, "rt") as f:
        while True:
            header = f.readline()
            if not header:
                break

            sequence = f.readline().strip()
            separator = f.readline()
            quality = f.readline().strip()

            if (
                not header.startswith("@")
                or not separator.startswith("+")
                or not sequence
                or len(sequence) != len(quality)
            ):
                raise ValueError(f"Invalid FASTQ record in {fastq_path}")

            length = len(sequence)
            length_counts[length // 100] += 1

            # Only short reads need 20-bp bins (50 bins: 0–1000 bp).
            if length < 1000:
                length_counts_zoom[length // 20] += 1

            encoded = np.frombuffer(
                quality.encode("ascii"),
                dtype=np.uint8
            )

            mean_error = error_probabilities[encoded].mean()

            if np.isnan(mean_error):
                raise ValueError(
                    f"Invalid Phred+33 quality character in {fastq_path}"
                )

            mean_quality = -10 * math.log10(float(mean_error))
            quality_counts[int(mean_quality // 0.5)] += 1
            total_reads += 1

    if total_reads == 0:
        raise ValueError(f"No FASTQ reads found in {fastq_path}")

    return {
        "length_counts": length_counts,
        "length_counts_zoom": length_counts_zoom,
        "quality_counts": quality_counts,
        "total_reads": total_reads,
    }

def save_qc_json(metrics, output_path):
    with open(output_path, "w") as f:
        json.dump(metrics, f, indent=4)


class NanoporeQC(circ_module.circ_template.CircTemplate):

    def __init__(self, argparse_arguments, program_name, version):
        self.cli_params = argparse_arguments
        self.program_name = program_name
        self.version = version

    def run_module(self):
        print("Running Nanopore QC")

        input_dirs = self.cli_params.input_dirs
        log_files = self.cli_params.log_files
        fastq_files = self.cli_params.fastq_files
        output_dir = self.cli_params.output_directory

        # Validate inputs
        if not input_dirs:
            raise ValueError(
                "At least one input directory is required."
            )

        if len(input_dirs) != len(log_files):
            raise ValueError(
                "The number of log files must match "
                "the number of input directories."
            )

        if (
            fastq_files is not None
            and len(fastq_files) != len(input_dirs)
        ):
            raise ValueError(
                "If FASTQ files are provided, "
                "there must be one per sample."
            )

        os.makedirs(output_dir, exist_ok=True)

        # Initialize dictionaries
        all_metrics = {}
        all_read_distributions = {}
        all_circrna_data = {}
        all_multiround_data = {}
        all_exon_counts = {}
        all_exon_lengths = {}

        # Loop through samples
        for i, (input_dir, log_path) in enumerate(
            zip(input_dirs, log_files)
        ):
            metrics = parse_slurm_log(log_path)
            metrics = calculate_qc_metrics(metrics)

            sample_name = metrics["sample"]

            if sample_name in all_metrics:
                raise ValueError(
                    f"Duplicate sample name: {sample_name}"
                )

            print(f"Processing sample: {sample_name}")

            # Extract filtering thresholds from the log
            metrics["nanofilt_thresholds"] = (
                parse_nanofilt_thresholds(log_path)
            )

            all_metrics[sample_name] = metrics

            circrna_data = extract_circrna_metrics(input_dir)

            all_circrna_data[sample_name] = circrna_data

            multiround_data = extract_multiround_metrics(input_dir)

            all_multiround_data[sample_name] = multiround_data

            print(f"Collected top circRNA and multi-round metrics for {sample_name}")

            exon_counts = count_exons_by_support(input_dir)

            all_exon_counts[sample_name] = exon_counts

            print(f"Collected exon support counts for {sample_name}")

            exon_lengths = get_exon_lengths(input_dir)

            if exon_lengths is not None:
                all_exon_lengths[sample_name] = exon_lengths

            # Optional FASTQ analysis
            if fastq_files is not None:
                fastq_path = fastq_files[i]

                read_distributions = (
                    calculate_read_distributions(fastq_path)
                )

                all_read_distributions[sample_name] = (
                    read_distributions
                )

                print(
                    f"Processed "
                    f"{read_distributions['total_reads']:,} "
                    f"FASTQ reads for {sample_name}"
                )

            # Save sample-specific metrics
            output_path = os.path.join(
                output_dir,
                f"{sample_name}_qc.json"
            )

            save_qc_json(metrics, output_path)
            print(f"Saved QC metrics to {output_path}")

        # Skip optional plots when FASTQ files are absent
        if fastq_files is None:
            print(
                "No FASTQ files provided. "
                "Skipping read-length and read-quality plots."
            )

        # Generate one PDF for the entire run
        pdf_path = os.path.join(
            output_dir,
            "nanopore_qc_report.pdf"
        )

        create_qc_report(
            all_metrics=all_metrics,
            output_path=pdf_path,
            all_exon_counts=all_exon_counts,
            all_read_distributions=all_read_distributions,
            all_exon_lengths=all_exon_lengths,
            all_circrna_data=all_circrna_data,
            all_multiround_data=all_multiround_data
        )

        print(f"Saved QC report to {pdf_path}")

        return all_metrics