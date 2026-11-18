#!/usr/bin/env Rscript
# Render both clinical figures from the same sources as the all-figure run.
plot_current_clinical <- function(root,output_dir) {
 inventories<-lapply(c('cav_evidence62','psa_evidence63'),function(id) {
  module<-new.env(parent=globalenv())
  source(file.path(root,'figures',paste0(id,'.R')),local=module)
  module$build_current_figure(output_dir)
 })
 invisible(do.call(rbind,inventories))
}
if(sys.nframe()==0L) {
 script<-grep('^--file=',commandArgs(FALSE),value=TRUE)
 if(!length(script))stop('Invoke this entry point with Rscript.')
 root<-dirname(normalizePath(gsub('~+~',' ',sub('^--file=','',script[1]),fixed=TRUE),mustWork=TRUE))
 source(file.path(root,'figures','figure_helpers.R'))
 output_dir<-figure_output_arg(file.path(root,'figures'))
 plot_current_clinical(root,output_dir)
 if(figure_update_requested())figure_promote(c('cav_evidence62','psa_evidence63'),output_dir,file.path(root,'figures'))
 cat('Regenerated the CAV and PsA figures using R in',normalizePath(output_dir,mustWork=TRUE),'\n')
}
