# Pairing of agent calling and user invocation modalities is associated with interaction time in delegated human–AI task planning

Analysis code · Version 1.0. This repository contains scripts, not the study data, results or manuscript artwork.

## Data access

The data are not publicly available. They include information the funder considers proprietary, and the ethics approval does not permit public release of individual records. Requests may be directed to the corresponding author and are subject to the funder's approval. This applies to derived participant and block tables as well as the original logs and survey.

## Main analysis

The analysis variable `feedback` in the code corresponds to invocation modality in the paper.

Both analyses used R 4.3.3 and emmeans 1.10.0. The original analysis used lme4 1.1-35.1, and the reproduction used lme4 2.1-0. The reproduction environment also included car 3.1-5, pbkrtest 0.5.5 and jsonlite 2.0.0. The input builder requires Python 3 (standard library).

For an authorized run, set `CODE` to the absolute path of this checkout and `HCI_RAWDATA` to the absolute path of the approved read-only input directory. Export both variables. The input layout is described at the top of `main/01_build_dataset.R`. Start in a **fresh private working directory outside both the checkout and the raw-input tree**. All relative paths below are resolved from that working directory. Do not run these commands in the checkout.

```sh
set -eu
: "${CODE:?Set the absolute code directory}" "${HCI_RAWDATA:?Set the approved raw input directory}"
umask 077
mkdir -p data results figures
Rscript --vanilla "$CODE/main/01_build_dataset.R"
Rscript --vanilla "$CODE/main/02_analysis.R"
Rscript --vanilla "$CODE/main/03_decomposition.R"
Rscript --vanilla "$CODE/main/04_figures.R"
python3 "$CODE/main/build_extra_components.py"
Rscript --vanilla "$CODE/main/05_review_analyses.R"
Rscript --vanilla "$CODE/main/06_figure_s3.R"
```

| Step | What it writes in the private working directory |
|---|---|
| 01 | Block records (`data/analysis_144.csv`) and participant records (`data/participants_48.csv`). |
| 02 | Statistical results and session information (`results/analysis_output.txt`). |
| 03 | Block-level components (`data/components_144.csv`) and aggregate decomposition results (`results/decomposition_output.txt`). |
| 04 | Aggregate tables (`results/cell_means.csv`, `results/dissociation.csv`) and Figures 2 and 3 (PNG/PDF). The script generates Figure 3 with two panels: panel a shows aggregate percentages, and panel b links observations for each participant. Figure 3 in the paper is a redraw of the aggregate percentages in panel a. |
| Python builder | Block-level phase and recovery measures (`data/review_extra_144.csv`), required by 05 and the exploratory scripts. |
| 05 | `results/review_output.txt` and Figure S3 (PNG/PDF), including block residuals and participant random-intercept points. |
| 06 | Regenerates Figure S3 at the same filenames and prints diagnostics. Its residuals and participant random-intercept quantiles are not aggregate-only artwork. |

## Exploratory analyses

Each protocol reads `analysis_144.csv` and `review_extra_144.csv` from its first argument. The second argument must be a **new** directory under an existing private parent, outside the input directory and the checkout. From the same private working directory after the Python builder:

```sh
Rscript --vanilla "$CODE/exploratory-v1/run.R" "$PWD/data" "$PWD/exploratory-v1-results"
Rscript --vanilla "$CODE/exploratory-v2/run.R" "$PWD/data" "$PWD/exploratory-v2-results"
Rscript --vanilla "$CODE/d21/run.R" "$PWD/data" "$PWD/d21-results"
```

The first exploratory protocol writes tests and contrasts; the second adds variance estimates and modality-compatibility contrasts (`mc.tsv`). D21 writes model results and phase-level residual standard deviations, not observation-level residual vectors. Keep the protocols and their outputs separate.

## Sensitivity tests for Table 2

The Kenward–Roger and parametric bootstrap p-values in Table 2 are calculated by `posthoc-set/run.R`.

From the private working directory, run `Rscript --vanilla "$CODE/posthoc-set/run.R" data/analysis_144.csv printed_cells.csv posthoc-results "$PRIOR_INT" "$PRIOR_COMP"` on a Unix-like system with `lme4` and `pbkrtest` installed. First create an empty `posthoc-results` directory and set `PRIOR_INT` and `PRIOR_COMP` to the previously reported ML likelihood-ratio p-values (numbers in [0,1], as reported to three decimals) for the calling-by-feedback interaction and the incompatibility term, respectively, each compared with the additive model. The first CSV must contain `tct`, `calling`, `feedback`, `participant`, and `scenario`. Supply `printed_cells.csv` with the header `calling,feedback,printed_S10` and nine rows in any order: one for each pairing of `LED`, `Sound`, or `Vibration` with `Voice`, `Button`, or `Gesture`, and the corresponding finite numeric cell value printed in Table S10. Insert `--check-paths` immediately after the script name to check paths and p-value arguments without reading either CSV or fitting models. A full run writes `gate.csv`, `diagnostics.csv`, `set_tests.csv`, `decomposition.csv`, `cells_weights.csv`, `unadjusted.csv`, `PB_diagnostics.csv`, `PB_boundary_counts.csv`, and `primary.csv` to the output directory; keep them private.

Generated files, logs and console output are not distributed with this code.

## How to cite

Version 1.0: https://doi.org/10.5281/zenodo.25371504

The manuscript is in preparation for submission. To cite the code, use the software citation in `CITATION.cff` (version 1.0).

**Corresponding author:** Junhyung Kim, Department of Psychiatry and Workplace Mental Health Institute, Kangbuk Samsung Hospital, Sungkyunkwan University School of Medicine, Seoul, Republic of Korea.

## License

The analysis code is distributed under the MIT License (see `LICENSE`).
