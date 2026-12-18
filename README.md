# Twenty years after ACL injury: static and dynamic clustering of one-leg hop kinematics

R code for my Master's Thesis in Data Analytics for Business (Università Cattolica del Sacro Cuore, Milan, 2026). Supervisor: Prof. Alessia Pini; co-supervisor: Prof. Andrea Cappozzo.

## The question

Do people still move differently about twenty years after an anterior cruciate ligament (ACL) tear? The data come from the KACL20 cohort (Umeå University, Sweden): 91 participants performing a one-leg hop for distance.

| Group | Treatment | Participants |
| --- | --- | --- |
| ACLR | Reconstructive surgery and physiotherapy | 27 |
| ACLPT | Physiotherapy only | 35 |
| CTRL | Controls with no knee injury | 29 |

Each participant is described by nine curves: hip, knee and foot angles, each in three planes (flexion–extension, abduction–adduction, internal–external rotation), on 148 instants of normalised time.

## Two unsupervised analyses

The models never use the clinical groups; the groups are used only afterwards, to read the results.

1. **Static clustering.** Weighted multivariate functional principal component analysis (MFPCA) of the nine curves after touch-down, then Gaussian mixture models (`mclust`) on the 7 scores that reach 80% of the weighted variance. The BIC selects a single component: no natural subgroups of participants.
2. **Dynamic clustering.** Each curve is represented by 15 cubic B-spline coefficients, which form a 3 × 3 matrix (joints × angles) at each of 15 positions along the hop. A matrix-variate hidden Markov model (`MatrixHMM`) with 3 states finds the phases of the hop without being told where take-off and touch-down are, and the three groups go through the same states in the same order.

The slides of the thesis defence are in [`slides/`](slides/Presentation_Thesis_Faoro.pdf).

## Repository structure

```
.
├── R/
│   ├── 00_setup.R                 paths shared by all scripts
│   ├── 01_data_overview.R         curves, group bands, timing of the knee peaks, correlations
│   ├── 02_phase_variance.R        variance between participants in each phase of the hop
│   ├── 03_fig_bsplines.R          B-spline basis and reconstruction of a knee curve
│   ├── 04_fig_mfpca_variance.R    share of variance of the nine signals (why the weights)
│   ├── 05_mfpca.R                 weighted MFPCA  ->  output/mfpca_results.rds
│   ├── 06_fig_mfpca_scree.R       scree and cumulative variance after touch-down
│   ├── 07_gmm_static.R            static clustering: Gaussian mixtures on the MFPCA scores
│   ├── 08_hmm_dynamic.R           dynamic clustering: matrix-variate HMM  ->  output/hmm_states.rds
│   ├── 09_fig_hmm_landing.R       knee curves after touch-down and the change of state at instant 117
│   ├── 10_fig_hmm_body.R          summary of the three states by clinical group
│   └── illustrations/             figures on simulated data used to explain the methods
│       ├── fig_gmm_mixture.R
│       ├── fig_gmm_models.R
│       └── fig_hmm_decoding.R
├── data/README.md                 description of the data file (data not included)
├── slides/                        defence presentation (PDF)
├── run_all.R                      runs every script in order
└── output/                        created by the scripts (not tracked)
```

## Outputs

| Script | Figures | Tables and objects |
| --- | --- | --- |
| `01_data_overview.R` | `fig1b_curves_all.pdf`, `fig1c_bands_all.pdf`, `fig_timing_knee.pdf` | `tab_corr.tex` |
| `02_phase_variance.R` | | console |
| `03_fig_bsplines.R` | `fig_bsplines_basis.pdf`, `fig_bsplines_recon.pdf` | |
| `04_fig_mfpca_variance.R` | `fig_mfpca_variance.pdf` | |
| `05_mfpca.R` | scree and modes of variation for each phase | `mfpca_results.rds`, `univariate_step.csv`, `windows_summary.csv` |
| `06_fig_mfpca_scree.R` | `fig_mfpca_scree.pdf` | |
| `07_gmm_static.R` | `fig_gmm_bic.pdf`, `fig_gmm_scores.pdf` | `tab_gmm_bic.tex` |
| `08_hmm_dynamic.R` | `fig_hmm_means.pdf`, `fig_hmm_sequences.pdf`, `fig_hmm_changes.pdf` | `tab_hmm_K.tex`, `tab_hmm_ci.tex`, `tab_hmm_groups.tex`, `tab_hmm_params.tex`, `hmm_states.rds` |
| `09_fig_hmm_landing.R` | `fig_hmm_landing.pdf` | |
| `10_fig_hmm_body.R` | `fig_hmm_body.pdf` | |
| `illustrations/` | `fig_gmm_mixture.pdf`, `fig_gmm_models.pdf`, `fig_hmm_decoding.pdf` | |

Each script also prints to the console the numbers quoted in the thesis.

## How to run

1. Place the data file in `data/` (see [`data/README.md`](data/README.md)).
2. Install the packages: `install.packages(c("MFPCA", "mclust", "MatrixHMM"))` (`splines` comes with R).
3. From the repository root, run all scripts with `Rscript run_all.R`, or run a single script with `Rscript R/07_gmm_static.R`. Scripts 06–07 need the output of `05_mfpca.R`, and script 10 needs the output of `08_hmm_dynamic.R`.

The first run of `08_hmm_dynamic.R` fits all hidden Markov models (2 to 6 states, five random starts each) and takes several minutes; the fits are saved in `output/` and reused afterwards.

## Notes

- **Take-off and touch-down.** The curves are aligned at take-off (instant 50) and touch-down (instant 99).
- **Weights.** In the weighted MFPCA each signal is weighted by one over its total variance, so that every signal contributes equally.
- **Software.** The full pipeline was re-run with R 4.3.3, MFPCA 1.3-11, funData 1.3-10, mclust 6.0.1 and MatrixHMM 1.0.0.

## References

- Happ, C. and Greven, S. (2018). Multivariate functional principal component analysis for data observed on different (dimensional) domains. *Journal of the American Statistical Association*.
- Hébert-Losier, K., Pini, A., Vantini, S., Strandberg, J., Abramowicz, K., Schelin, L. and Häger, C. K. (2015). One-leg hop kinematics 20 years following anterior cruciate ligament rupture: Data revisited using functional data analysis. *Clinical Biomechanics*, 30, 1153–1161.
- Scrucca, L., Fraley, C., Murphy, T. B. and Raftery, A. E. (2023). *Model-Based Clustering, Classification, and Density Estimation Using mclust in R*.
- Tomarchio, S. D., Punzo, A. and Maruotti, A. (2022). Parsimonious hidden Markov models for matrix-variate longitudinal data. *Statistics and Computing*.
- Tomarchio, S. D. (2025). Heavy-tailed matrix-variate hidden Markov models. *Computational Statistics & Data Analysis*.

## License

Code released under the MIT License (see [`LICENSE`](LICENSE)). The data are not part of this repository.
