#!/usr/bin/env Rscript
# Independently reaggregate saved decisions and rebuild the CAV replay in R.
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
root <- dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE),mustWork=TRUE))
args <- commandArgs(TRUE)
out <- if(length(args)==2L && args[1L]=="--output") args[2L] else if(!length(args)) file.path(root,"build/r-verification") else stop("Usage: Rscript Verify_Results.R [--output DIRECTORY]")

# Keep explicit output arguments away from the frozen public payload.
if(!startsWith(path.expand(out),"/")) out<-file.path(getwd(),path.expand(out))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
out<-normalizePath(out,mustWork=TRUE)
if((out==root || startsWith(out,paste0(root,"/"))) &&
   !(out==file.path(root,"build") || startsWith(out,paste0(root,"/build/"))))
  stop("Choose an output directory under build/ or outside the repository.")

runner <- file.path(R.home("bin"),"Rscript")
run <- function(script,args) {
  code <- system2(runner,c("--vanilla",shQuote(file.path(root,script)),vapply(args,shQuote,"")))
  if(code!=0L)stop("R verification failed: ",script)
}
run("revision/round62/simulations/verify_saved_results62.R",c("--output",file.path(out,"saved_results.json")))
run("revision/round62/clinical/run_clinical_R62.R",c("--output-dir",file.path(out,"clinical")))
run("revision/round62/clinical/clinical_verify_R62.R",c("--output-dir",file.path(out,"clinical-audit")))
cat("Native R checks passed. Fresh records:",out,"\n")
