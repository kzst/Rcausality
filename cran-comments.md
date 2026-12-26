## Rcausality 0.0.14

This version follows 0.0.13 (published on 2026-12-19) closely, for two
reasons:

* The check of R-devel on Fedora (clang) reports for 0.0.13 "Please ensure
  forceSymbols = TRUE in dynlib 'Rcausality'". The compiled routines are
  called only through their registered symbols; `src/init.cpp` now calls
  `R_forceSymbols(dll, TRUE)` in an initialisation hook of the Rcpp
  registration (`[[Rcpp::init]]`), so that `R_init_Rcausality()`, which
  `Rcpp::compileAttributes()` generates, turns the lookup by name off. A
  call by name is now refused.
* An internal review of the Bayesian variants found that two reported
  Bayes factors did not mean what the documentation said: the Bayes factor
  of the first significant lag order (`lag = "first"`) averaged Bayes
  factors that were computed on different samples, and the Bayes factor of
  `"df"` and `"rf_granger"` ignored the condition that their statistic be
  positive. Both are corrected (see NEWS.md), every Bayesian result now
  states which kind of quantity it holds, and the help pages are more
  precise. The frequentist results do not change. The one change of the
  interface is a new optional argument of `surrogate_bf()` (`censor`).

Local check (Ubuntu 24.04, R 4.3.3, g++ 13.3, two cores), `R CMD check
--as-cran`: 0 errors. The two warnings and five of the six notes come from
the check machine (locale `en_US.UTF-8` not available, missing
`inconsolata.sty` for the PDF manual and the `.tex` file it leaves behind,
'reticulate' and 'V8' not installed, system clock not verifiable, a
compiler flag); one note is the installed size (5.2 Mb, of which the
compiled code 2.1 Mb and the four vignettes 1.5 Mb). Run times: examples
11 s, with `--run-donttest` 39 s, tests 39 s, re-building of the vignettes
38 s. On CRAN the incoming-feasibility check will report the days since the
last update (see above).

## Rcausality 0.0.13 -- correction of the issue reported on 2026-12-18

This version corrects the problem that the M1-SAN check (ASAN and UBSAN on
macOS) found in 0.0.12, reported by Prof. Ripley on 2026-12-18:

    knn.cpp:24: runtime error: reference binding to null pointer of type
    'const value_type' (in RowMat::dist, called from cond_var_radius_cpp)

With no conditions on the past (the first step of `df_variance()` and of the
method `"df"`, a constraint matrix with no columns), the max-norm distance of
`src/knn.cpp` took `&v[0]` of an empty `std::vector`. The distance of an
empty set of conditions is now zero without indexing the vector, and the
rows are reached through `v.data()`; the Euclidean neighbour distances
(`knn_dist_cpp()`) get the same guard. No result changes: the 73 results of
all methods (classical and Bayesian, with and without a link) and of
`df_variance()`, `dimensional_causality()` and `corr_dim()` are identical
before and after the correction.

We reproduced the report on Linux (g++ 13.3 with `-fsanitize=undefined`,
the example of `df_variance()` and the tests). With the correction,
`R CMD check` of a build with `-fsanitize=undefined` gives no sanitizer
report in the examples, the tests or the vignettes.

The version also contains the changes prepared since 0.0.12 (see NEWS.md):

* `rcausality(..., bayes = TRUE, prior = "minnesota", lag = "first")`
  stopped with an error (`invalid 'nrow' value`).
* The Bayesian decision of the method `"df"` did not apply a condition of
  the frequentist test (a statistic that is not positive is no evidence of
  a link), so that it could declare links that the test rates with p = 1.

Both are corrected, with tests (`tests/testthat/test-fixes-0.0.13.R`). The
method `"df"` gains, as options, the estimator of the conditional variance
with which its source paper computes its example (the Gaussian conditional
variance) and a search for the smallest number of conditions; the default
results do not change (tests in `tests/testthat/test-df-estimator.R`).
Apart from these, only the documentation of `lag`, the wording of two
warnings and the README change.

Local check (Ubuntu 24.04, R 4.3.3, g++ 13.3, two cores), `R CMD check
--as-cran`: 0 errors. The incoming-feasibility note reports the days since
the last update (this version is the correction requested on 2026-12-18).
The two warnings and four notes come from the check machine (locale
`en_US.UTF-8` not available, missing `inconsolata.sty` for the PDF manual
and the `.tex` file it leaves behind, no `tidy`, system clock not
verifiable, a compiler flag); one note is the installed size (5.1 Mb, of
which the compiled code 2.0 Mb and the four vignettes 1.5 Mb). Run times:
examples with `--run-donttest` 33 s, tests 33 s, re-building of the
vignettes 34 s.

## Rcausality 0.0.12 -- resubmission after the review of 2026-11-14

Thank you for the review. The three points:

* *Single quotes in Title and Description.* Only the names of software are
  quoted now ('Python', 'tigramite'); the quotes around the class name and
  the method names are removed.
* *Acronyms in the Description.* All are written out or explained where
  they first occur (the complexity-based causal discovery of hidden common
  causes (CCDH); the combination of the Peter-Clark algorithm with momentary
  conditional independence tests (PCMCI); Bayesian information criterion,
  processor cores, partial information decomposition, degrees of freedom).
* *No more than 2 cores.* Examples, vignettes and tests ask for at most two
  workers. The review made us look for other sources: the forests of one
  method were predicted without an explicit number of threads ('ranger'
  then uses all cores), which is corrected, and a test asserts it. A call
  made inside a worker of the package now always runs serially, so that the
  number of processes cannot exceed `cores`, and `cores = "auto"` respects
  `_R_CHECK_LIMIT_CORES_` and `OMP_THREAD_LIMIT`.

Run times (local: Ubuntu 24.04, R 4.3.3, two cores; `R CMD check --as-cran`
about 3.5 minutes in total): examples 11 s, with `--run-donttest` 38 s, the
slowest example 2.3 s; tests 38 s (the long-running tests are skipped on
CRAN); re-building of the four vignettes 44 s (their long-running results
are precomputed in `vignettes/precomputed/`, the code shown is the code
that produced them).

`R CMD check --as-cran`: 0 errors. One warning and two notes come from the
check machine (locale, system clock not verifiable, a compiler flag). One
note on the installed size (5.1 Mb on this machine, of which the compiled
code 2.0 Mb and the four vignettes 1.5 Mb).

The other changes of this version are described in NEWS.md.

## Rcausality 0.0.3

A unified interface (the method, its Bayesian variant and the number of cores
as options of every call), every method for panel data (unit, group and
pooled level, with Bayesian variants), the analysis of the causal drivers of
one explained variable, panel-aware placebo / robustness / comparison /
forecasting tools, and a fourth vignette (see NEWS.md).

* local: Ubuntu 24.04, R 4.3.3, `R CMD check --as-cran`: 0 errors; the only
  warnings / notes come from the check machine (locale, missing
  `inconsolata.sty`, compiler flags, no `tidy`).
* The long-running tests are skipped on CRAN; the simulation table and the
  model-free panel examples of the new vignette are precomputed
  (`vignettes/precomputed/`, the code shown is the code that produced them).
* `panel_granger()` (0.0.2) is kept as a wrapper of the new
  `panel_causality()`; its result class changed (`causpanel`).

## Rcausality 0.0.2

New methods and tools (see NEWS.md): Toda-Yamamoto, Diks-Panchenko and
random-forest Granger tests, frequency-domain decomposition, the
hierarchical Minnesota prior for short series, panel Granger tests,
placebo / time-reversal / robustness analyses, forecast models built from
the links of any method, and a third vignette.

* local: Ubuntu 24.04, R 4.3.3, `R CMD check --as-cran`: 0 errors; the only
  warnings / notes come from the check machine (locale, missing
  `inconsolata.sty`, compiler flags, no `tidy`).
* Tests about 45 s, examples (with --run-donttest) about 40 s, the three
  vignettes about 40 s together (long-running results precomputed in
  `vignettes/precomputed/`).
* `ranger` stays in Suggests: the random-forest functions check for it and
  the tests and vignette chunks skip without it.

## Rcausality 0.0.1 -- first CRAN submission (resubmission)

### Changes after the incoming pre-tests of 2026-10-29

* Windows ERROR "connections left open" in the examples of
  `?Rcausality-parallel`: the socket cluster used for `cores > 1` on Windows
  was kept for the session; it is now started for the call and stopped when
  the call returns, so no connection outlives a call.
* Windows NOTE "Overall checktime 13 min > 10 min": the long-running tests
  are skipped on CRAN (`skip_on_cran()`; they run with `devtools::test()`),
  and the benchmark / method-comparison results of the vignettes are
  precomputed (shipped in `vignettes/precomputed/`, the code shown is the
  code that produced them). Locally the tests now take about 45 s and the
  two vignettes about 30 s.
* Debian NOTE on the example of `pcmci_available()` (CPU time > 2.5 x
  elapsed, from starting Python): the examples that start Python are now in
  `\dontrun{}`, and the vignette does not start Python during `R CMD check`.
* The words flagged as possibly misspelled in DESCRIPTION are author names
  (Aihara, Benko, Granger, Hirata, Jakovac, Krakovska, Kurbucz, Runge,
  Stippinger, Telcs, Zlatniczki), method acronyms (CCDH, PCMCI, PID, df) and
  "et al."; they are spelled correctly.

### Test environments

* local: Ubuntu 24.04, R 4.3.3 (R CMD check --as-cran)
* macOS (maintainer's machine), R 4.5 (devtools::check())

### R CMD check results

0 errors | 0 warnings | 0 notes (apart from the "new submission" NOTE).

### Comments

* The package compiles a small Rcpp back-end (max-norm nearest-neighbour
  searches); no system requirements beyond a C++ compiler.
* The optional PCMCI wrapper (`pcmci()`) uses the Python package tigramite
  through reticulate (Suggests). All tests and vignette chunks that need it
  are skipped when it is not available, so no Python is needed for the
  checks.
* `ranger` (Suggests) is needed only by the df-entropy method; the tests
  and the vignette chunk skip without it.
* Examples run in well under 5 s each (the longer illustrations are in
  \donttest); the test suite takes about 45 s on CRAN, the two vignettes
  about 30 s together.
* Parallel execution (`cores`) is off by default; the examples and tests
  that exercise it use at most two workers (forked on Unix-alikes; the
  socket-cluster tests are skipped on CRAN).
* The DOIs in the Description refer to the published methods implemented
  by the package.
* No code is ported from the authors' reference implementations; the
  methods are implemented from the papers (see README, "Ported code").
