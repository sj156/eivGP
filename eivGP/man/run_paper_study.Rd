\name{run_paper_study}
\alias{run_paper_study}
\title{Run a complete numerical paper study}
\usage{run_paper_study(study = c("study1", "study2"), args = list(), repo_root = getwd())}
\arguments{
\item{study}{Univariate or multivariate study.}
\item{args}{Named CLI-style character options. Component defaults to all; core runs the original grid, complete-case runs the Study I additions, and mechanism runs the targeted Study II comparisons. Action defaults to plan. The mixing-plots option defaults to true and saves three figures in each selected component's mixing-plots folder after report or run; set it to false to skip plotting. No diagnostic plotting occurs during plan, data or fit. The gp-response-latent and cc-response-latent options separately control prospective input integration for response scores (defaults 1 and 4); latent controls observable-mean integration. The pilot profile selects two replications and two calibration levels for Study II mechanism, or one replication in both regimes at calibration 50 for Study I complete-case.}
\item{repo_root}{Checkout containing renv.lock and numerical scripts.}}
\description{Runs simulation data generation, fitting, diagnostics and scoring. For the settings used in the paper, see \file{paper/study1-README.md} and \file{paper/study2-README.md}. Each guide gives the EIV-GP and competitor commands for its study.}
\value{Invisibly, component results, with generated figure paths in the mixing_plots attribute when plotting is enabled.}

\section{Calibrated comparisons}{Set \code{args$component = "publication"} to select a stage
(\code{"pilot"}, \code{"integration"}, or \code{"full"}).
Setting \code{args$component = "follow-up"} selects the full stage by default.
Both studies compare calibration sizes 20 and 50. Study I also compares the two
within-category regimes. For Study II, FULL evaluates saved fits, CUT removes
response feedback, and the complete-case methods fit their response models to
the calibrated records. The paper scripts select the reported replications for
each comparison.}
