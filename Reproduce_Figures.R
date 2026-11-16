#!/usr/bin/env Rscript
# Regenerate all seven current figures from saved results using base R.
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE),mustWork=TRUE))
args <- commandArgs(TRUE)
out <- if(length(args)==2L && args[1]=="--output") args[2] else if(!length(args)) file.path(root,"build/figures") else stop("Usage: Rscript Reproduce_Figures.R [--output DIRECTORY]")

# Keep explicit output arguments away from the frozen public payload.
if(!startsWith(path.expand(out),"/")) out<-file.path(getwd(),path.expand(out))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
out<-normalizePath(out,mustWork=TRUE)
if((out==root || startsWith(out,paste0(root,"/"))) &&
   !(out==file.path(root,"build") || startsWith(out,paste0(root,"/build/"))))
  stop("Choose an output directory under build/ or outside the repository.")

source(file.path(root,"Clinical_Figures.R"))
plot_current_clinical(root,out)
sim <- file.path(root,"revision/round62/simulations/results")
s <- read.csv(file.path(sim,"summary.csv"))
methods <- c("E_growth","E_power","GS","Fixed")
labels <- c("Growth-selected E","Power-selected E","Calibrated GS","Terminal score")
colours <- c("#2166AC","#B2182B","#1B7837","#6A3D9A")
for(alpha in c(.05,.025)) for(truth in c("Alternative","Null")) {
  metric<-if(truth=="Alternative")"power" else "null"
  level<-if(alpha==.05)"005" else "0025"
  pdf(file.path(out,paste0(metric,"_comparison_alpha",level,".pdf")),width=7,height=6.3)
  layout(rbind(c(1,2),c(3,4),c(5,5)),heights=c(1,1,.24))
  par(mar=c(4.5,4.2,2.1,1),cex=.8)
  selected<-if(truth=="Null")1:3 else 1:4
  for(sc in c("S1","S2")) for(scheme in c("exact","interval")) {
    d<-s[s$scenario==sc & s$scheme==scheme & s$truth==truth & s$alpha==alpha,]
    ylim<-if(truth=="Alternative")c(0,1) else c(0,if(alpha==.05).065 else .035)
    plot(c(100,2000),ylim,type="n",log="x",xaxt="n",xlab="Total sample size",
         ylab=if(truth=="Alternative")"Power" else "Null crossing probability",main=paste(sc,scheme))
    axis(1,at=c(100,200,500,1000,2000),labels=c(100,200,500,1000,2000))
    if(truth=="Null")abline(h=alpha,lty=3,col="grey45")
    for(j in selected) {
      a<-d[d$procedure==methods[j],];a<-a[order(a$n),]
      stopifnot(nrow(a)==5L)
      lines(a$n,a$probability,col=colours[j],lty=j,pch=j,type="b")
      use<-a$mcse>0
      segments(a$n[use],pmax(0,a$probability[use]-a$mcse[use]),a$n[use],a$probability[use]+a$mcse[use],col=colours[j])
      segments(a$n[use]/1.025,pmax(0,a$probability[use]-a$mcse[use]),a$n[use]*1.025,pmax(0,a$probability[use]-a$mcse[use]),col=colours[j])
      segments(a$n[use]/1.025,a$probability[use]+a$mcse[use],a$n[use]*1.025,a$probability[use]+a$mcse[use],col=colours[j])
    }
  }
  par(mar=c(0,0,0,0));plot.new()
  legend("center",labels[selected],col=colours[selected],lty=selected,pch=selected,ncol=2,bty="n",cex=.85)
  dev.off()
}
p<-read.csv(file.path(sim,"pilot_curves.csv"))
pdf(file.path(out,"pilot_power_vs_eta62.pdf"),width=7,height=6.3)
layout(rbind(c(1,2),c(3,4),c(5,5)),heights=c(1,1,.24))
  par(mar=c(4.5,4.2,2.1,1),cex=.8)
for(sc in c("S1","S2"))for(n in c(100L,200L)) {
  z<-p[p$scenario==sc & p$n==n & p$alpha==.05,]
  plot(range(-z$eta),range(c(0,z$crossing_probability)),type="n",xlab="Tilt magnitude |eta|",ylab="Pilot crossing probability",main=paste(sc,"n =",n))
  for(i in 1:2) {
    a<-z[z$scheme==c("exact","interval")[i],];a<-a[order(-a$eta),]
    lines(-a$eta,a$crossing_probability,lty=i)
    for(j in 1:2) {
      use<-tolower(as.character(a[[c("selected_growth","selected_power")[j]]]))=="true"
      points(-a$eta[use],a$crossing_probability[use],col=colours[j],pch=c(16,15)[j])
    }
  }
}
par(mar=c(0,0,0,0));plot.new()
legend("center",c("Exact","Interval","Growth selection","Power selection"),lty=c(1,2,NA,NA),pch=c(NA,NA,16,15),col=c("black","black",colours[1:2]),ncol=2,bty="n",cex=.85)
dev.off()
# The earlier calibrated comparison is a separate historical benchmark in the supplement.
a<-read.csv(file.path(root,"revision/round61/work/gs_calibration61/final_verified_results/summary.csv"))
a<-a[a$truth=="Alternative",]
pm<-c("E_all","E_annual","GS_calibrated","OBF_1.96","Fixed")
# Preserve the actual procedure name used in the imported table.
if(!"OBF_1.96" %in% a$procedure) pm[4]<-unique(a$procedure[grepl("OBF",a$procedure)])[1]
pdf(file.path(out,"gs_calibration61.pdf"),width=10,height=6.6)
layout(rbind(1:4,5:8,rep(9,4)),heights=c(1,1,.24))
par(mar=c(4.5,4.2,2.1,1),cex=.72)
for(metric in c("rejection_probability","mean_capped_stop"))for(sc in c("S1","S2"))for(scheme in c("exact","interval")) {
  d<-a[a$scenario==sc & a$scheme==scheme,]
  yr<-if(metric=="rejection_probability")c(0,1) else range(c(0,d$mean_capped_stop))
  plot(c(100,2000),yr,type="n",log="x",xaxt="n",xlab="Sample size",ylab=if(metric=="rejection_probability")"Power" else "Mean capped years",main=paste(sc,scheme))
  axis(1,at=c(100,500,2000),labels=c(100,500,2000))
  for(j in seq_along(pm)) {
    z<-d[d$procedure==pm[j],];z<-z[order(z$n),];stopifnot(nrow(z)==5L)
    se<-z[[if(metric=="rejection_probability")"mcse" else "mean_capped_stop_mcse"]]
    lines(z$n,z[[metric]],col=j,lty=j,pch=j,type="b")
    use<-se>0
    segments(z$n[use],pmax(0,z[[metric]][use]-se[use]),z$n[use],z[[metric]][use]+se[use],col=j)
  }
}
par(mar=c(0,0,0,0));plot.new()
legend("center",c("E every release","E annually","Calibrated GS","OBF(1.96)","Terminal score"),col=1:5,lty=1:5,pch=1:5,ncol=3,bty="n",cex=.85)
dev.off()
cat("Regenerated seven figures from saved results in",out,"\n")
