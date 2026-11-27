# Psychological health networks in a student and a clinical sample

Analysis code for the study comparing undirected (Gaussian graphical model, GGM) and causal discovery (Fast Causal Inference, FCI) networks of nine psychological health indicators in a student sample and a clinical sample.

## Contents

`network_analysis_student_vs_clinic.R` runs all analyses reported in the paper:

1. Data preparation, missing data (predictive mean matching), descriptives and between-sample differences (Welch *t*, Hedges' *g*), and univariate normality
2. Gaussian graphical models (ggmModSelect, Spearman correlations)
3. Centrality, bridge centrality, and bootstrapped accuracy and stability (bootnet)
4. Node predictability
5. Network Comparison Test (EBICglasso, 5,000 permutations; ggmModSelect as sensitivity analysis)
6. Fast Causal Inference on the full samples and across 500 subsamples, with stability of edges and endpoint marks (Spearman correlations; Pearson as sensitivity analysis)
7. Integrated edge table (GGM, NCT, and FCI) and Table 1

Figures and tables are written to `outputs/`, and a full results summary to `outputs/results_summary.txt`.

## Data

The data are not publicly available because they include health information from a clinical sample. The script expects two SPSS files in the same folder, `fci_student.sav` and `fci_clinic.sav`, with one row per participant and the following variables (mean scores):

| Variable | Indicator | Instrument | Range |
|---|---|---|---|
| `PosAff` | Positive affect | SPANE | 1–5 |
| `NegAff` | Negative affect | SPANE | 1–5 |
| `LS` | Life satisfaction | SWLS | 1–5 (students); 1–7 (clinical sample) |
| `SA` | Self-acceptance | PWB | 1–6 |
| `EM` | Environmental mastery | PWB | 1–6 |
| `AU` | Autonomy | PWB | 1–6 |
| `DEP` | Depression | DASS-21 | 0–3 |
| `ANX` | Anxiety | DASS-21 | 0–3 |
| `STR` | Stress | DASS-21 | 0–3 |

## Requirements

R 4.6.0 with the packages haven 2.5.5, naniar 1.1.0, mice 3.19.0, bootnet 1.8, qgraph 1.10.1, networktools 1.6.0, pcalg 2.7-12, NetworkComparisonTest 2.2.3, ggplot2 4.0.3, patchwork 1.3.2, flextable 0.10.0, and officer 0.7.6.

## How to run

From the folder that contains the script and the data:

```
Rscript network_analysis_student_vs_clinic.R
```

Random seeds are fixed in the script, so results are reproducible. Bootstraps and the Network Comparison Test are saved as `.RDS` files the first time they are computed and loaded in later runs; delete these files to recompute them. A full run from scratch takes several hours.

## Citation

[Reference of the paper, to be added upon publication.]

## License

MIT License (see `LICENSE`).
