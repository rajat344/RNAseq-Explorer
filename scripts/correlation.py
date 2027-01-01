from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]

COUNTS_FILE = ROOT / "data" / "processed" / "counts.csv"
METADATA_FILE = ROOT / "metadata" / "samples.csv"

RESULTS_DIR = ROOT / "results" / "qc"
FIGURES_DIR = ROOT / "figures" / "qc"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)


def load_data():
    counts = pd.read_csv(COUNTS_FILE)
    metadata = pd.read_csv(METADATA_FILE)

    if "gene_id" not in counts.columns:
        raise ValueError("gene_id column is missing from counts.csv.")

    sample_columns = [
        column for column in counts.columns
        if column != "gene_id"
    ]

    if not sample_columns or not all(
        column.endswith("_count") for column in sample_columns
    ):
        raise ValueError("Expected sample count columns ending in '_count'.")

    if counts["gene_id"].isna().any() or counts["gene_id"].duplicated().any():
        raise ValueError("Missing or duplicate gene IDs detected.")

    sample_names = [
        column.removesuffix("_count")
        for column in sample_columns
    ]

    if len(sample_names) != len(set(sample_names)):
        raise ValueError("Duplicate sample names found in count matrix.")

    if metadata["sample"].duplicated().any():
        raise ValueError("Duplicate sample names found in metadata.")

    if set(sample_names) != set(metadata["sample"]):
        raise ValueError("Count matrix and metadata samples do not match.")

    metadata = (
        metadata.set_index("sample")
        .loc[sample_names]
        .reset_index()
    )

    expression = counts[sample_columns].copy()
    expression.columns = sample_names

    if expression.isna().any().any():
        raise ValueError("Missing count values detected.")

    if (expression < 0).any().any():
        raise ValueError("Negative counts detected.")

    if (expression % 1 != 0).any().any():
        raise ValueError("Non-integer values detected in raw counts.")

    if (expression.sum(axis=0) == 0).any():
        raise ValueError("A sample has zero total counts.")

    return expression, metadata


def normalize_counts(expression):
    library_sizes = expression.sum(axis=0)

    cpm = expression.div(library_sizes, axis=1) * 1_000_000

    return np.log2(cpm + 1)


def calculate_correlation(expression):
    return expression.corr(method="pearson")


def save_correlation_matrix(correlation):
    correlation.to_csv(
        RESULTS_DIR / "sample_correlation.csv"
    )


def plot_heatmap(correlation, metadata):
    sample_order = metadata["sample"].tolist()

    correlation = correlation.loc[
        sample_order,
        sample_order
    ]

    plt.figure(figsize=(11, 9))

    plt.imshow(
        correlation,
        aspect="auto",
        interpolation="nearest"
    )

    plt.colorbar(label="Pearson correlation")

    plt.xticks(
        range(len(sample_order)),
        sample_order,
        rotation=90
    )

    plt.yticks(
        range(len(sample_order)),
        sample_order
    )

    plt.xlabel("Sample")
    plt.ylabel("Sample")
    plt.title("Sample-to-sample RNA-seq correlation")

    plt.tight_layout()

    plt.savefig(
        FIGURES_DIR / "sample_correlation_heatmap.png",
        dpi=300
    )

    plt.close()


def main():
    expression, metadata = load_data()

    log_cpm = normalize_counts(expression)

    correlation = calculate_correlation(log_cpm)

    save_correlation_matrix(correlation)

    plot_heatmap(correlation, metadata)

    off_diagonal = correlation.values[
        ~np.eye(len(correlation), dtype=bool)
    ]

    print(f"Mean pairwise correlation: {off_diagonal.mean():.3f}")
    print(f"Minimum pairwise correlation: {off_diagonal.min():.3f}")
    print(f"Maximum pairwise correlation: {off_diagonal.max():.3f}")

    print(
        f"Correlation matrix: "
        f"{RESULTS_DIR / 'sample_correlation.csv'}"
    )

    print(
        f"Correlation heatmap: "
        f"{FIGURES_DIR / 'sample_correlation_heatmap.png'}"
    )


if __name__ == "__main__":
    main()