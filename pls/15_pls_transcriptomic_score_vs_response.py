# -*- coding: utf-8 -*-
"""
15_pls_transcriptomic_score_vs_response.py

Partial least squares (PLS) regression of bulk RNA-seq expression on a
functional or clinical response to elexacaftor/tezacaftor/ivacaftor (ETI).

For each analysis, a one-component PLS model is fitted between the expression
of the 2,000 most variable genes and the response. The model gives:
  - a donor-specific PLS score (the projection of each sample onto the
    PLS component), which is compared with the response;
  - a weight for each gene, and the gene's contribution to the score.

Three analyses are run:

  name                  expression data             response
  --------------------  --------------------------  ------------------------------
  fresh_ussing_fsk      fresh nasal brushings       Ussing chamber FSK + ETI response
  cultured_ussing_fsk   day-28 nasal cultures       Ussing chamber FSK + ETI response
  fresh_relative_fev1   fresh nasal brushings       relative change in FEV1 after ETI

The plots are made by 16_pls_plot_scores.py from the tables written here.

Inputs (all directly in DATA_DIR, not part of this repository):
  fresh_brush_rna_bulk_seq_data.tpm.tsv
      TPM table of the fresh brushings; column 2 holds gene symbols,
      columns 3 onwards hold one column per sample.
  fresh_bulk_genes_le10_nonMT.txt
      Genes kept for the fresh data (sufficiently expressed, non-mitochondrial),
      one gene symbol per line.
  cultured_rna_bulk_seq_data.tpm.tsv
      TPM table of the cultured samples (gene symbols as row names).
  cultured_bulk_genes_le10_nonMT.txt
      Genes kept for the cultured data, one gene symbol per line.
  Ussing_chamber_responses.xlsx
      Ussing chamber responses per donor (first column: donor ID;
      second column: forskolin (FSK) stimulated response after ETI rescue;
      third column: CFTR inhibitor response).
  FEV1_responses_at_the_time_of_brush.xlsx
      Clinical FEV1 data per donor (first column: donor ID).

Outputs (in OUTPUT_DIR), for each analysis <name>:
  <name>_gene_contributions.csv   PLS weight and contribution of each gene
  <name>_scores.csv               PLS score and response of each donor
  pls_summary.csv                 correlation of score and response, all analyses

Usage:
  python 15_pls_transcriptomic_score_vs_response.py [DATA_DIR] [OUTPUT_DIR]

Requirements: see pls/requirements.txt.
"""

import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.cross_decomposition import PLSRegression
from sklearn.preprocessing import StandardScaler


# ---------------------------------------------------------------------------
# PATHS
# Set DATA_DIR to the folder that holds the input files listed above, or pass
# it (and OUTPUT_DIR) on the command line.
# ---------------------------------------------------------------------------
DATA_DIR = sys.argv[1] if len(sys.argv) > 1 else "."
OUTPUT_DIR = sys.argv[2] if len(sys.argv) > 2 else "pls_output"

# Number of most variable genes used in the PLS model.
N_TOP_VARIABLE_GENES = 2000

# Analyses to run: name -> (expression data set, response).
ANALYSES = {
    "fresh_ussing_fsk": ("fresh", "ussing_fsk"),
    "cultured_ussing_fsk": ("cultured", "ussing_fsk"),
    "fresh_relative_fev1": ("fresh", "relative_fev1"),
}


# ---------------------------------------------------------------------------
# Reading the input data
# ---------------------------------------------------------------------------

def read_gene_list(path):
    """Read a list of gene symbols, one per line."""
    with open(path, "r") as f:
        return [line.strip() for line in f]


def filter_genes(tpm, gene_list_path):
    """Keep the genes in the gene list, and one row per gene symbol.

    Some gene symbols (e.g. CD99) appear twice in the TPM tables; only the
    first occurrence is kept.
    """
    tpm = tpm[tpm.index.isin(read_gene_list(gene_list_path))]
    return tpm.loc[~tpm.index.duplicated(keep="first"), :]


def read_fresh_expression():
    """TPM of the fresh nasal brushings: genes x samples."""
    # Column 0 is the Ensembl ID, column 1 the gene symbol (used as index);
    # the remaining columns are the samples.
    tpm = pd.read_csv(os.path.join(DATA_DIR, "fresh_brush_rna_bulk_seq_data.tpm.tsv"),
                      sep="\t", index_col=1).iloc[:, 1:]
    return filter_genes(tpm, os.path.join(DATA_DIR, "fresh_bulk_genes_le10_nonMT.txt"))


def read_cultured_expression():
    """TPM of the day-28 CF nasal cultures: genes x samples.

    The table holds CF and non-CF cultures at two time points. Column names
    look like 'CF080N1C_day_26_cultured_19_24592': the first 8 characters are
    the donor ID and characters 13-14 are the day of culture. Only CF samples
    from the late time point (day 26-30, called day 28 in the manuscript) are
    kept, and the columns are renamed to the donor ID.
    """
    tpm = pd.read_csv(os.path.join(DATA_DIR, "cultured_rna_bulk_seq_data.tpm.tsv"),
                      sep="\t", index_col=0)
    tpm = filter_genes(tpm, os.path.join(DATA_DIR, "cultured_bulk_genes_le10_nonMT.txt"))

    keep = {}
    for column in tpm.columns:
        donor, day = column[:8], column[13:15]
        if column.startswith("CF") and day[0] in ("2", "3"):
            keep[column] = donor
    tpm = tpm[list(keep)]
    tpm.columns = [keep[column] for column in tpm.columns]
    return tpm


def read_ussing_fsk_response():
    """Ussing chamber FSK-stimulated response after ETI rescue, per donor."""
    path = os.path.join(DATA_DIR, "Ussing_chamber_responses.xlsx")
    response = pd.read_excel(path, index_col=0)
    # First data column: FSK response (second column, the CFTR inhibitor
    # response, is not used here).
    return response.iloc[:, 0].dropna()


def read_relative_fev1_response():
    """Relative change in FEV1 after starting ETI, per donor."""
    path = os.path.join(DATA_DIR, "FEV1_responses_at_the_time_of_brush.xlsx")
    response = pd.read_excel(path, index_col=0)
    # The column headers in the spreadsheet contain non-breaking spaces.
    response.columns = [str(c).replace("\xa0", " ") for c in response.columns]
    return response["FEV1 relative change (=<3mos? After ETI)"].dropna()


READ_EXPRESSION = {
    "fresh": read_fresh_expression,
    "cultured": read_cultured_expression,
}

READ_RESPONSE = {
    "ussing_fsk": read_ussing_fsk_response,
    "relative_fev1": read_relative_fev1_response,
}


# ---------------------------------------------------------------------------
# PLS
# ---------------------------------------------------------------------------

def run_pls(tpm, response):
    """Fit a one-component PLS model of the response on gene expression.

    Steps: keep the donors with both expression and response data,
    log2(TPM + 1), keep the most variable genes, z-score each gene, fit PLS.

    Returns
      gene_table  DataFrame indexed by gene: PLS weight and contribution
      scores      DataFrame indexed by donor: PLS score and response
      stats       dict of summary statistics
    """
    # Donors present in both tables.
    samples = sorted(set(response.index) & set(tpm.columns))
    y = response.loc[samples].values

    # log2(TPM + 1) puts expression on a scale where differences are
    # comparable across genes of different abundance.
    expr = np.log2(tpm[samples] + 1)

    # Keep the most variable genes: this makes the model more stable.
    variance = expr.var(axis=1)
    top_genes = variance.sort_values(ascending=False).head(N_TOP_VARIABLE_GENES).index
    X = expr.loc[top_genes].T  # samples x genes

    # z-score each gene so that all genes enter PLS on the same scale.
    Xz = StandardScaler().fit_transform(X)

    pls = PLSRegression(n_components=1)
    pls.fit(Xz, y)

    # Gene weights on the PLS component. Multiplying them by the gene's
    # standard deviation (on the log2 scale) gives its contribution, which
    # avoids over-weighting genes that vary little but were scaled up by
    # the z-scoring.
    weights = pd.Series(pls.x_weights_.ravel(), index=X.columns)
    contribution = weights * X.std(axis=0)

    gene_table = pd.DataFrame({
        "pls_weight": weights,
        "gene_contribution": contribution,
    })
    gene_table.index.name = "gene"
    gene_table = gene_table.reindex(
        contribution.abs().sort_values(ascending=False).index)

    # Donor-specific PLS score: projection of each sample on the component.
    pls_score = pls.transform(Xz).ravel()
    scores = pd.DataFrame({"PLS_score": pls_score, "response": y},
                          index=pd.Index(samples, name="donor"))

    # Correlation of the score with the response.
    pearson_r, pearson_p = pearsonr(pls_score, y)
    spearman_rho, spearman_p = spearmanr(pls_score, y)
    stats = {
        "n_donors": len(samples),
        "pearson_r": pearson_r,
        "pearson_p": pearson_p,
        "spearman_rho": spearman_rho,
        "spearman_p": spearman_p,
    }
    return gene_table, scores, stats


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    summary = {}
    for name, (data_set, response_name) in ANALYSES.items():
        tpm = READ_EXPRESSION[data_set]()
        response = READ_RESPONSE[response_name]()

        gene_table, scores, stats = run_pls(tpm, response)

        gene_table.to_csv(os.path.join(OUTPUT_DIR, f"{name}_gene_contributions.csv"))
        scores.to_csv(os.path.join(OUTPUT_DIR, f"{name}_scores.csv"))
        summary[name] = stats
        print(f"{name}: n = {stats['n_donors']}, "
              f"Spearman rho = {stats['spearman_rho']:.2f} "
              f"(p = {stats['spearman_p']:.3g})")

    summary = pd.DataFrame(summary).T.astype({"n_donors": int})
    summary.index.name = "analysis"
    summary.to_csv(os.path.join(OUTPUT_DIR, "pls_summary.csv"))


if __name__ == "__main__":
    main()
