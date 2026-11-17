#!/usr/bin/env Rscript
# The clinical figure uses exactly the same current source as the all-figure run.
plot_current_clinical <- function(root,output_dir) {
 module<-new.env(parent=globalenv())
 source(file.path(root,'figures','cav_evidence62.R'),local=module)
 module$build_current_figure(output_dir)
}
if(sys.nframe()==0L) {
 script<-grep('^--file=',commandArgs(FALSE),value=TRUE)
 if(!length(script))stop('Invoke this entry point with Rscript.')
 root<-dirname(normalizePath(gsub('~+~',' ',sub('^--file=','',script[1]),fixed=TRUE),mustWork=TRUE))
 source(file.path(root,'figures','figure_helpers.R'))
 output_dir<-figure_output_arg(file.path(root,'figures'))
 plot_current_clinical(root,output_dir)
 if(figure_update_requested())figure_promote('cav_evidence62',output_dir,file.path(root,'figures'))
 cat('Regenerated the current CAV figure using R in',normalizePath(output_dir,mustWork=TRUE),'\n')
}
