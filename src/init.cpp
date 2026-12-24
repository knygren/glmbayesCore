// init.cpp
// Extra steps for the package's DLL init routine. Rcpp::compileAttributes()
// adds a call to every [[Rcpp::init]] function into R_init_glmbayesCore()
// in RcppExports.cpp, after R_registerRoutines() and R_useDynamicSymbols().
//
// R_forceSymbols(dll, TRUE) makes .Call() accept only the registered symbol
// objects (as RcppExports.R uses, e.g. .Call(`_glmbayesCore_...`)), never a
// routine name given as a character string. CRAN's r-devel fedora-clang check
// asks for this ("Please ensure forceSymbols = TRUE in dynlib"); see
// 'Registering native routines' in Writing R Extensions. C-callable routines
// registered with R_RegisterCCallable() are unaffected.

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

// [[Rcpp::init]]
void glmbayesCore_force_symbols(DllInfo* dll) {
  R_forceSymbols(dll, TRUE);
}
