## Compile a standalone tikz/LaTeX figure source to PDF, and copy the
## result to `out`.  Compiled in the source's own directory so that
## \input{tikz_preamble} is found.  `deps` is unused, but passing a
## target here (e.g. the shared preamble) makes the figure rebuild
## when that file changes.
##
## Can also be called directly, outside targets, e.g.
##   build_tikz("fig_source/dag.tex", "figures/dag.pdf")

build_tikz <- function(src, out, deps = NULL){
  src <- normalizePath(src, mustWork = TRUE)
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  owd <- setwd(dirname(src))
  on.exit(setwd(owd))
  pdf <- tinytex::latexmk(basename(src), engine = "pdflatex", clean = TRUE)
  setwd(owd)
  built <- file.path(dirname(src), pdf)
  file.copy(built, out, overwrite = TRUE)
  file.remove(built)
  out
}
