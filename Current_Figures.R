#!/usr/bin/env Rscript
# Regenerate, using R, the three figures included by the December 2026 combined manuscript:
# coefficient_operating_characteristics, cav_evidence62 and psa_descriptive_focus.
# Default output: build/current-figures. figures/current_manuscript/ holds the committed renderings.
script<-grep('^--file=',commandArgs(FALSE),value=TRUE)
if(!length(script))stop('Invoke this entry point with Rscript.')
root<-dirname(normalizePath(gsub('~+~',' ',sub('^--file=','',script[1]),fixed=TRUE),mustWork=TRUE))
figure_dir<-file.path(root,'figures')
source(file.path(figure_dir,'figure_helpers.R'))
args<-commandArgs(TRUE)
output_dir<-if(length(args)==2L&&args[1]=='--output')path.expand(args[2]) else if(!length(args))file.path(root,'build','current-figures') else
 stop('Usage: Rscript Current_Figures.R [--output DIRECTORY]',call.=FALSE)
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
inventory<-lapply(current_manuscript_figures,function(id) {
 module<-new.env(parent=globalenv())
 source(file.path(figure_dir,paste0(id,'.R')),local=module)
 module$build_current_figure(output_dir)
})
write.csv(do.call(rbind,inventory),file.path(output_dir,'FIGURE_INVENTORY.csv'),row.names=FALSE)
cat('Regenerated the three current manuscript figures using R in',normalizePath(output_dir,mustWork=TRUE),'\n')
