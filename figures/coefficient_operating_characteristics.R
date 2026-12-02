#!/usr/bin/env Rscript
# Regenerate this manuscript figure from its local, full-precision CSV input.
.figure_source <- local({
 candidates<-vapply(sys.frames(),function(f)if(is.null(f$ofile))'' else as.character(f$ofile),character(1))
 matching<-candidates[basename(candidates)=='coefficient_operating_characteristics.R']
 if(length(matching))normalizePath(tail(matching,1),mustWork=TRUE) else {
  arg<-grep('^--file=',commandArgs(FALSE),value=TRUE)
  if(!length(arg))stop('Cannot locate this figure source.')
  normalizePath(gsub('~+~',' ',sub('^--file=','',arg[1]),fixed=TRUE),mustWork=TRUE)
 }
})
source(file.path(dirname(.figure_source),'figure_helpers.R'),local=TRUE)
build_current_figure <- function(output_dir=file.path(dirname(.figure_source),'..','build','figures')) {
 render_current_figure('coefficient_operating_characteristics',dirname(.figure_source),output_dir)
}
if(sys.nframe()==0L) {
 output_dir<-figure_output_arg(dirname(.figure_source))
 result<-build_current_figure(output_dir)
 if(figure_update_requested())figure_promote(sub('[.]R$','',basename(.figure_source)),output_dir,dirname(.figure_source))
 cat('Regenerated coefficient_operating_characteristics.pdf using R in',normalizePath(output_dir,mustWork=TRUE),'\n')
}
