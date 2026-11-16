#!/usr/bin/env Rscript
# Native-R audit using the recovered, unchanged R/C++ engine.
# Uses the caller's installed R/Rcpp and writes to a fresh output directory.
file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)[[1L]]
source(file.path(dirname(normalizePath(gsub("~+~"," ",sub("^--file=", "", file_arg),fixed=TRUE))), "simulation_cli62.R"))
opt <- sim62_args(list(output=file.path(SIM62_HERE,"native_r_results_new"), `paths-only`=FALSE,
                      `null-reps`=50000L, `alternative-reps`=10000L), flags="paths-only")
out <- sim62_fresh_output(opt$output)
core <- new.env(parent=globalenv())
source(file.path(SIM62_WORKSPACE,"round61/recovered_code/simulations/code/simulation_core.R"), local=core)
core$ensure_simulation_kernels()
start <- proc.time()[["elapsed"]]
writeLines(c(R.version.string, capture.output(sessionInfo()),
             paste("Rcpp",as.character(packageVersion("Rcpp"))),
             "This is a fresh native-R simulation, not a replay of archived R 4.4.0 random streams."),
           file.path(out,"runtime.txt"))

export_paths <- function(sc, n, reps, seed, truth, tag) {
  sc$n <- n
  data <- core$simulate_latent(if (truth=="Null") core$null_version(sc) else sc,reps,seed)
  subjects <- data.frame(replicate=rep(seq_len(reps),each=n), subject=rep(seq_len(n),reps),
                         group=as.vector(t(data$group)),event=as.vector(t(data$event_time)),
                         censor=as.vector(t(data$last_visit)))
  write.csv(subjects,file.path(out,paste0("subjects_",tag,".csv")),row.names=FALSE)
  all <- list()
  for (scheme in c("exact","interval")) {
    u <- core$build_updates(data,sc,if(scheme=="exact") 1 else 0,"mixed")
    w <- core$weights_for(u,sc$target_weight)
    mom <- core$hypergeom_mean_var(u$n1,u$n0,u$d)
    U <- core$row_cumsums(w*(u$x-mom$mean)); V <- core$row_cumsums(w*w*mom$var)
    for (eta in c(-1.25,-.35,-.015)) {
      inc <- core$table_loge(u$n1,u$n0,u$d,u$x,eta*w)
      le <- core$row_cumsums(inc)
      for (r in seq_len(reps)) {
        if (u$count[r]==0L) next
        j <- seq_len(u$count[r])
        all[[length(all)+1L]] <- data.frame(scheme=scheme,replicate=r,update=j,eta=eta,
          n1=u$n1[r,j],n0=u$n0[r,j],d=u$d[r,j],y=u$x[r,j],time=u$time[r,j],w=w[r,j],
          increment=inc[r,j],loge=le[r,j],U=U[r,j],V=V[r,j])
      }
    }
  }
  write.csv(do.call(rbind,all),file.path(out,paste0("paths_",tag,".csv")),row.names=FALSE)
}
for (s in seq_along(core$SCENARIOS)) {
  sc <- core$SCENARIOS[[s]]
  export_paths(sc,12L,8L,620100L+s,"Alternative",paste0("S",s,"_n12"))
  export_paths(sc,2000L,6L,620200L+s,"Null",paste0("S",s,"_n2000"))
}
cat("Native deterministic-path exports completed\n");flush.console()
if (isTRUE(opt[["paths-only"]])) quit(save="no",status=0)

wilson <- function(k,n) {
  z<-qnorm(.975);p<-k/n;den<-1+z*z/n;mid<-(p+z*z/(2*n))/den
  half<-z*sqrt(p*(1-p)/n+z*z/(4*n*n))/den;c(mid-half,mid+half)
}
summaries<-list();seeds<-list()
for (s in seq_along(core$SCENARIOS)) {
  sc<-core$SCENARIOS[[s]];sc$n<-2000L
  settings<-list(list(n=2000L,reps=as.integer(opt[["null-reps"]]),truth="Null",eta=if(s==1L) -.393061224489796 else -.216632653061224))
  if(s==1L) settings[[2L]]<-list(n=500L,reps=as.integer(opt[["alternative-reps"]]),truth="Alternative",eta=log(.7))
  for(setting in settings) {
    sc$n<-setting$n;data_sc<-if(setting$truth=="Null")core$null_version(sc) else sc
    outputs<-list();chunks<-ceiling(setting$reps/250L)
    for(b in seq_len(chunks)) {
      nr<-min(250L,setting$reps-(b-1L)*250L)
      seed<-620000000L+s*1000000L+setting$n*100L+b
      seeds[[length(seeds)+1L]]<-data.frame(scenario=paste0("S",s),n=setting$n,truth=setting$truth,batch=b,seed=seed,reps=nr)
      data<-core$simulate_latent(data_sc,nr,seed)
      for(scheme in c("exact","interval")) {
        u<-core$build_updates(data,data_sc,if(scheme=="exact")1 else 0,"mixed")
        ev<-core$evaluate_updates(u,setting$eta,sc$target_weight,sc$horizon)
        for(alpha in c(.05,.025)) {
          hit<-ev$loge_path>=log(1/alpha)
          reject<-rowSums(hit)>0L;first<-max.col(hit,ties.method="first")
          stop<-rep(as.numeric(sc$horizon),nr);rr<-which(reject)
          if(length(rr))stop[rr]<-u$time[cbind(rr,first[rr])]
          if(alpha==.05) stopifnot(identical(reject,ev$reject),max(abs(stop-ev$stop_time))<1e-12)
          outputs[[length(outputs)+1L]]<-data.frame(scenario=paste0("S",s),n=setting$n,truth=setting$truth,
            scheme=scheme,alpha=alpha,replicate=(b-1L)*250L+seq_len(nr),eta=setting$eta,
            reject=as.integer(reject),stop=stop,terminal_loge=ev$terminal_loge)
        }
      }
      if(b%%20L==0L){cat(sprintf("S%d n%d %s batch %d/%d elapsed %.1fs\n",s,setting$n,setting$truth,b,chunks,proc.time()[["elapsed"]]-start));flush.console()}
    }
    result<-do.call(rbind,outputs)
    con<-gzfile(file.path(out,sprintf("native_S%d_n%d_%s.csv.gz",s,setting$n,tolower(setting$truth))),"wt")
    write.csv(result,con,row.names=FALSE);close(con)
    for(scheme in c("exact","interval"))for(alpha in c(.05,.025)) {
      a<-result[result$scheme==scheme & result$alpha==alpha,]
      nn<-nrow(a);pp<-mean(a$reject);ci<-wilson(sum(a$reject),nn)
      summaries[[length(summaries)+1L]]<-data.frame(scenario=paste0("S",s),n=setting$n,truth=setting$truth,
        scheme=scheme,alpha=alpha,eta=setting$eta,replicates=nn,crossings=sum(a$reject),probability=pp,
        mcse=sqrt(pp*(1-pp)/nn),wilson_lower=ci[1],wilson_upper=ci[2],mean_capped_stop=mean(a$stop),
        stop_mcse=sd(a$stop)/sqrt(nn),mean_terminal_loge=mean(a$terminal_loge))
    }
    write.csv(do.call(rbind,summaries),file.path(out,"summary.csv"),row.names=FALSE)
    write.csv(do.call(rbind,seeds),file.path(out,"seed_ledger.csv"),row.names=FALSE)
  }
}
writeLines(sprintf("Elapsed seconds: %.3f",proc.time()[["elapsed"]]-start),file.path(out,"completed.txt"))
cat("Native R audit complete\n")
