#!/usr/bin/env Rscript
# Draw the current descriptive CAV figure from the checked November paths.
plot_current_clinical <- function(root, output_dir) {
  data_file <- file.path(root, "revision/round62/clinical/results/cav_revised_paths62.csv")
  x <- read.csv(data_file)
  x <- x[abs(x$q-.25)<1e-12 & abs(x$floor-.5)<1e-12 & tolower(as.character(x$delay_death))=="false",]
  stopifnot(nrow(x)>0L, all(is.finite(x$e)), all(x$e>0))
  profiles <- c("LR","GB","PP","FH","GT","LR--GT")
  colours <- c("#222222","#0072B2","#009E73","#D55E00","#CC79A7","#E69F00")
  dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
  pdf(file.path(output_dir,"cav_evidence62.pdf"),width=7,height=4.4)
  on.exit(dev.off(),add=TRUE)
  par(mar=c(4.2,4.3,1,1))
  plot(range(c(0,x$look_time)), range(c(1,20,x$e)),type="n",log="y",
       xlab="Endpoint release time (years)",ylab="Descriptive evidence")
  for(i in seq_along(profiles)) {
    d<-x[x$weight==profiles[i],];d<-d[order(d$look_time),]
    lines(c(0,d$look_time),c(1,d$e),type="s",col=colours[i],lty=i,lwd=1.6)
  }
  abline(h=20,lty=3,col="grey45")
  legend("topright",profiles,col=colours,lty=seq_along(profiles),lwd=1.6,bty="n",ncol=2)
  invisible(nrow(x))
}
if (sys.nframe()==0L) {
  script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  root <- dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE),mustWork=TRUE))
  args <- commandArgs(TRUE)
  out <- if(length(args)==2L && args[1]=="--output") args[2] else if(!length(args)) file.path(root,"build/figures") else stop("Usage: Rscript Clinical_Figures.R [--output DIRECTORY]")

# Keep explicit output arguments away from the frozen public payload.
if(!startsWith(path.expand(out),"/")) out<-file.path(getwd(),path.expand(out))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
out<-normalizePath(out,mustWork=TRUE)
if((out==root || startsWith(out,paste0(root,"/"))) &&
   !(out==file.path(root,"build") || startsWith(out,paste0(root,"/build/"))))
  stop("Choose an output directory under build/ or outside the repository.")
  plot_current_clinical(root,out)
  cat("Regenerated the current descriptive CAV figure in",out,"\n")
}
