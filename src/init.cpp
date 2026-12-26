// Native routine registration: the routines are called only through their registered symbols (R/RcppExports.R), so
// that the symbol lookup by name is switched off (R_forceSymbols), as `R CMD check` asks since R-devel r91138
// (2026-12-22). Rcpp's generated R_init_Rcausality() calls this hook after it has registered the routines.
#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// [[Rcpp::init]]
void Rcausality_force_symbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
