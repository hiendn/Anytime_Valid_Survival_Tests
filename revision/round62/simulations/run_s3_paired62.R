#!/usr/bin/env Rscript
# Added targeted contrast requested by coordinator after primary evidence sealed.
# One S3/n500 interval cell, PP versus LR; no larger weight-grid expansion.
file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)[[1L]]
source(file.path(dirname(normalizePath(gsub("~+~"," ",sub("^--file=", "", file_arg),fixed=TRUE))), "simulation_cli62.R"))
opt <- sim62_args(list(output=file.path(SIM62_HERE,"s3_paired_results_new")))
out <- sim62_fresh_output(opt$output)
B<-new.env(parent=globalenv())
source(file.path(SIM62_WORKSPACE,"round61/recovered_code/simulations/code/run_practical_battery.R"),local=B)
B$CORE$ensure_simulation_kernels()
sc<-B$ENGINE$new_mixed_scenario(name="weights_2",description="Early effect",target_weight="logrank",
 n=500L,horizon=12L,base_rate=.1,cure_control=0,cure_treatment=0,hazard_ratio=1,
 dropout_probability=1-exp(-.07*.5))
seed_base<-20260901L+50000000L+3000000L
pilot_seed<-seed_base+200L
pilot<-B$custom_latent_piecewise(sc,1000L,pilot_seed,.5,1,1,5)
pilot_updates<-B$build(pilot,sc,"interval")
denom<-B$scaled_weights(pilot_updates)$scales
stopifnot(round(1/denom[["Peto--Peto"]],5)==1.35791)
archive<-read.csv(file.path(SIM62_WORKSPACE,"round61/recovered_code/simulations/results/two_scheme_weight_battery.csv"))
ref<-archive[archive$scenario=="Early effect" & archive$n==500L & archive$scheme=="interval" & archive$truth=="Alternative",]
etas<-setNames(ref$eta,ref$weight)
settings<-data.frame(method=c("LR","PP"),weight=c("Logrank","Peto--Peto"),
 eta=etas[c("Logrank","Peto--Peto")],normalization_denominator=denom[c("Logrank","Peto--Peto")],
 normalization_multiplier=1/denom[c("Logrank","Peto--Peto")],pilot_seed=pilot_seed,pilot_reps=1000L)
write.csv(settings,file.path(out,"fixed_specifications.csv"),row.names=FALSE)
eval_pair<-function(data,label,seed,batch=1L,first=0L) {
 updates<-B$build(data,sc,"interval");mats<-B$all_weight_matrices(updates)
 result<-data.frame(experiment=label,replicate=first+seq_len(nrow(data$group)),seed=seed,batch=batch)
 for(i in seq_len(nrow(settings))) {
  method<-settings$method[i];weight<-settings$weight[i]
  ev<-B$evaluate_weight_e(updates,weight,settings$normalization_denominator[i],settings$eta[i],6,.5,mats[[weight]])
  result[[paste0(method,"_reject")]]<-as.integer(ev$reject)
  result[[paste0(method,"_stop")]]<-ev$stop
  result[[paste0(method,"_terminal_loge")]]<-ev$terminal
 }
 result
}
fresh<-list()
for(batch in seq_len(40L)) {
 seed<-623030000L+batch
 dat<-B$custom_latent_piecewise(sc,250L,seed,.5,.65,1,5)
 fresh[[batch]]<-eval_pair(dat,"fresh_independent_evaluation",seed,batch,(batch-1L)*250L)
}
fresh<-do.call(rbind,fresh)
archived_seed<-seed_base+10000L+200L+10L
dat<-B$custom_latent_piecewise(sc,5000L,archived_seed,.5,.65,1,5)
replay<-eval_pair(dat,"targeted_archived_seed_regeneration",archived_seed)
stopifnot(abs(mean(replay$LR_reject)-.5954)<1e-12,abs(mean(replay$PP_reject)-.6680)<1e-12)
raw<-rbind(fresh,replay)
con<-gzfile(file.path(out,"paired_replicates.csv.gz"),"wt");write.csv(raw,con,row.names=FALSE);close(con)
summary<-list()
for(label in unique(raw$experiment)) {
 z<-raw[raw$experiment==label,];d<-z$PP_reject-z$LR_reject;ds<-z$PP_stop-z$LR_stop
 se<-sd(d)/sqrt(nrow(z));difference<-mean(d)
 summary[[length(summary)+1L]]<-data.frame(experiment=label,scenario="S3",n=500L,scheme="interval",alpha=.05,
 replicates=nrow(z),LR_power=mean(z$LR_reject),PP_power=mean(z$PP_reject),
 LR_mcse=sqrt(mean(z$LR_reject)*(1-mean(z$LR_reject))/nrow(z)),PP_mcse=sqrt(mean(z$PP_reject)*(1-mean(z$PP_reject))/nrow(z)),
 PP_minus_LR=difference,paired_mcse=se,normal_lower=difference-1.96*se,normal_upper=difference+1.96*se,
 mean_stop_PP_minus_LR=mean(ds),stop_difference_mcse=sd(ds)/sqrt(nrow(z)),
 disagreements=sum(d!=0))
}
summary<-do.call(rbind,summary);write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
writeLines(c(R.version.string,capture.output(sessionInfo()),
 "Frozen normalization reconstructed using the archived 1000-path null pilot seed; not retuned on new evaluation paths.",
 "Same archived eta values read at full CSV precision. Fresh 10000-path paired experiment reported separately from 5000-path archived-seed regeneration."),file.path(out,"provenance.txt"))
print(settings,digits=16);print(summary,digits=10)
