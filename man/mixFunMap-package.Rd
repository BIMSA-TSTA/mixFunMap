\name{mixFunMap-package}
\alias{mixFunMap-package}
\alias{snp_process}
\alias{kinship_vanraden}
\alias{get_kinship}
\alias{stabilize_kinship}
\alias{stabilize_K}
\alias{gompertz_mu}
\alias{gompertz_jac}
\alias{logistic_mu}
\alias{logistic_jac}
\alias{init_logistic}
\alias{mean_gompertz}
\alias{mean_logistic}
\alias{mean_sigmoid}
\alias{lop_basis}
\alias{mean_lop}
\alias{mean_sigmoid_diff}
\alias{sad1_base}
\alias{get_SAD1_base}
\alias{fit_mixfunmap}
\alias{fit_mixfunmap_diff}
\alias{scan_mixfunmap}
\alias{estimate_effect}
\alias{plot_fit}
\alias{plot_qq}
\alias{plot_manhattan}
\alias{plot_effect}
\alias{plot_effect_heatmap}
\alias{plot_diff_fit}
\alias{qkfunmap_null}
\alias{qkfunmap_scan}
\alias{scan_snp_QK}
\alias{fit_curve_param_LMM}
\alias{predict_curve_matrix}
\alias{evaluate_curve_fit}
\alias{extract_scan_pvals}
\alias{simulate_genotype}
\alias{simulate_gompertz_qtl}
\alias{run_simulation_once}
\alias{evaluate_scan_once}
\alias{benchmark_type1}
\alias{benchmark_power}
\alias{summarise_simulation}
\title{mixFunMap prototype functions}
\description{
Prototype functions for Q+K mixed functional mapping of dynamic traits. The
package now exposes a high-level fit-scan-effect workflow around modular mean
functions. The current implementation includes SNP preprocessing, VanRaden
kinship, Gompertz and logistic mean curves, automatic sigmoid-family selection,
Legendre orthogonal polynomial flexible trajectories, two-environment sigmoid
difference curves, P3D-style SNP scanning, Wald testing, C++ dense and
Henderson mixed-model-equation solvers, dynamic effect summaries, ggplot2
plotting helpers, and simulation helpers for relaxed type I error and power
benchmarks.
}
\details{
This is an early development package refactored from the working scripts in
the surrounding project. The recommended user workflow is
\code{fit_mixfunmap()}, \code{scan_mixfunmap()}, \code{estimate_effect()}, then
\code{plot_fit()}, \code{plot_qq()}, \code{plot_manhattan()}, or
\code{plot_effect()}. Plotting helpers return \code{ggplot} objects. The
lower-level \code{qkfunmap_null()} and \code{qkfunmap_scan()} interfaces remain
available for compatibility.
}
\keyword{package}
