# -*- coding: utf-8 -*-
"""
16_pls_plot_scores.py

Scatter plots of the donor-specific PLS score against the response, with a
linear regression line and its 95% confidence interval, for the three
analyses of 15_pls_transcriptomic_score_vs_response.py:

  fresh_ussing_fsk      fresh brushings  vs  Ussing chamber FSK + ETI response
  cultured_ussing_fsk   day-28 cultures  vs  Ussing chamber FSK + ETI response
  fresh_relative_fev1   fresh brushings  vs  relative change in FEV1 after ETI

Inputs (in OUTPUT_DIR, written by script 15):
  <name>_scores.csv

Outputs (in OUTPUT_DIR):
  <name>_scatterplot.png

Usage:
  python 16_pls_plot_scores.py [OUTPUT_DIR]

Requirements: see pls/requirements.txt.
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")  # write files only, no window
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


# ---------------------------------------------------------------------------
# PATHS
# The folder with the output of script 15; the figures are written there too.
# ---------------------------------------------------------------------------
OUTPUT_DIR = sys.argv[1] if len(sys.argv) > 1 else "pls_output"

# y-axis label of each analysis.
RESPONSE_LABELS = {
    "fresh_ussing_fsk":
        "F508del-CFTR channel stimulation\nafter rescue with ETI, Ieq (µA/cm²)",
    "cultured_ussing_fsk":
        "F508del-CFTR channel stimulation\nafter rescue with ETI, Ieq (µA/cm²)",
    "fresh_relative_fev1": "relative FEV1 change",
}


def plot_scores(scores, y_label, path):
    """Scatter plot of PLS score vs response with a regression line."""
    fig, ax = plt.subplots(figsize=(6, 6))

    # Points, least-squares line and its 95% confidence band.
    sns.regplot(data=scores, x="PLS_score", y="response", ax=ax, ci=95,
                scatter_kws={"s": 50, "alpha": 0.8},
                line_kws={"linewidth": 2})

    sns.despine(ax=ax)  # remove top and right axis lines
    ax.set_xlabel("Donor specific PLS Score")
    ax.set_ylabel(y_label)
    ax.margins(x=0.05, y=0.05)

    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main():
    sns.set(style="white", context="paper", font_scale=1.4)

    for name, y_label in RESPONSE_LABELS.items():
        scores = pd.read_csv(os.path.join(OUTPUT_DIR, f"{name}_scores.csv"),
                             index_col=0)
        plot_scores(scores, y_label,
                    os.path.join(OUTPUT_DIR, f"{name}_scatterplot.png"))


if __name__ == "__main__":
    main()
