#!/usr/bin/env Rscript
# Targeted checks with archived seeds under newer native R (not an environment replay).
file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)[[1L]]
source(file.path(dirname(normalizePath(gsub("~+~"," ",sub("^--file=", "", file_arg),fixed=TRUE))), "simulation_cli62.R"))
opt <- sim62_args(list(output=file.path(SIM62_HERE,"archive_seed_results_new")))
out <- sim62_fresh_output(opt$output)
B<-new.env(parent=globalenv())
source(file.path(SIM62_WORKSPACE,"round61/recovered_code/simulations/code/run_practical_battery.R"),local=B)
B$CORE$ensure_simulation_kernels()
all<-list();summ<-list()
capture_result<-function(data,sc,scheme,eta,label,seed,batch=1L) {
 u<-B$build(data,sc,scheme)
 ev<-B$CORE$evaluate_updates(u,eta,sc$target_weight,sc$horizon)
 data.frame(check=label,scenario=if(sc$name=="latency_ph")"S1" else "S2",n=sc$n,scheme=scheme,
            batch=batch,seed=seed,replicate=seq_along(ev$reject),eta=eta,reject=as.integer(ev$reject),
            stop=ev$stop_time,terminal_loge=ev$terminal_loge,events=rowSums(u$d))
}
for(si in seq_along(B$ENGINE$SCENARIOS)) {
 sc<-B$ENGINE$null_version(B$ENGINE$SCENARIOS[[si]]);sc$n<-2000L
 seed<-20260901L+5000000L+1000L+100L*(si-1L)
 data<-B$custom_latent(sc,5000L,seed,.5)
 eta<-if(si==1L)-.393061224489796 else -.216632653061224
 ans<-capture_result(data,sc,"exact",eta,"primary_n2000_archived_seed",seed)
 all[[length(all)+1L]]<-ans
 cat(sprintf("Primary S%d: power %.4f, events %.4f\n",si,mean(ans$reject),mean(ans$events)));flush.console()
 rm(data,ans);invisible(gc(FALSE))
}
sc<-B$ENGINE$SCENARIOS[[1L]];sc$n<-500L
for(b in seq_len(20L)) {
 seed<-71000000L+30000000L+1000000L+200000L+b
 # This is the actual archived fixed-reference generator: Exp(1) divided
 # by the piecewise rate, even when the early and late rates coincide.
 data<-B$custom_latent_piecewise(sc,250L,seed,.5,.65,.65,Inf)
 for(scheme in c("exact","interval"))
  all[[length(all)+1L]]<-capture_result(data,sc,scheme,log(.7),"fixed_S1_n500_archived_seeds",seed,b)
}
raw<-do.call(rbind,all)
for(label in unique(raw$check))for(sc in unique(raw$scenario))for(scheme in unique(raw$scheme)) {
 z<-raw[raw$check==label & raw$scenario==sc & raw$scheme==scheme,]
 if(!nrow(z))next
 summ[[length(summ)+1L]]<-data.frame(check=label,scenario=sc,n=z$n[1],scheme=scheme,eta=z$eta[1],
   replicates=nrow(z),probability=mean(z$reject),mcse=sqrt(mean(z$reject)*(1-mean(z$reject))/nrow(z)),
   mean_capped_stop=mean(z$stop),stop_mcse=sd(z$stop)/sqrt(nrow(z)),mean_events=mean(z$events),
   mean_terminal_loge=mean(z$terminal_loge))
}
con<-gzfile(file.path(out,"replicates.csv.gz"),"wt");write.csv(raw,con,row.names=FALSE);close(con)
write.csv(do.call(rbind,summ),file.path(out,"summary.csv"),row.names=FALSE)
writeLines(c(R.version.string,capture.output(sessionInfo()),
 "Archived seeds and source used under the R version recorded above; original environment was R4.4.0/arm64. Numerical agreement is assessed after running, not assumed."),file.path(out,"runtime.txt"))
cat("Targeted archived-seed checks complete\n")
