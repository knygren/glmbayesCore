## Was this installation of glmbayesCore built with OpenCL support?
glmbayesCore_has_opencl()

## Full report on GPUs, drivers, OpenCL runtimes and library paths.  It can
## offer to add missing paths, so run it interactively.
if (interactive()) {
  diagnose_glmbayes()
}
