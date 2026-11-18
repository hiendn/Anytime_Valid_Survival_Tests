#!/usr/bin/env Rscript
# Regenerate all eight figures as alternative renderings through its corresponding figures/*.R.
script<-grep('^--file=',commandArgs(FALSE),value=TRUE)
if(!length(script))stop('Invoke this entry point with Rscript.')
root<-dirname(normalizePath(gsub('~+~',' ',sub('^--file=','',script[1]),fixed=TRUE),mustWork=TRUE))
figure_dir<-file.path(root,'figures')
source(file.path(figure_dir,'figure_helpers.R'))
output_dir<-figure_output_arg(figure_dir)
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
inventory<-lapply(figure_ids,function(id) {
 module<-new.env(parent=globalenv())
 source(file.path(figure_dir,paste0(id,'.R')),local=module)
 module$build_current_figure(output_dir)
})
if(figure_update_requested())figure_promote(figure_ids,output_dir,figure_dir)
write.csv(do.call(rbind,inventory),file.path(output_dir,'FIGURE_INVENTORY.csv'),row.names=FALSE)
cat('Regenerated all eight manuscript figures using R in',normalizePath(output_dir,mustWork=TRUE),'\n')
