#!/usr/bin/env Rscript
# Native R/C++ implementation of independent growth/power selection.
# Frozen manuscript results use Python RNG. This driver uses independent R streams.
file_arg<-grep('^--file=',commandArgs(FALSE),value=TRUE)[[1L]]
source(file.path(dirname(normalizePath(gsub('~+~',' ',sub('^--file=','',file_arg),fixed=TRUE))),'simulation_cli62.R'))
opt<-sim62_args(list(output=file.path(SIM62_HERE,'native_primary_new'),pilot=5000L,evaluation=10000L,
 `large-null`=50000L,batch=250L,`sample-sizes`='100,200,500,1000,2000',scenarios='S1,S2',
 calibration=file.path(SIM62_HERE,'r_calibration','calibration.csv'), `export-subjects`=FALSE),flags='export-subjects')
for(p in c('data.table','jsonlite','digest','Rcpp'))if(!requireNamespace(p,quietly=TRUE))stop('Required package: ',p)
for(k in c('pilot','evaluation','large-null','batch')) {
 opt[[k]]<-as.integer(opt[[k]]);if(is.na(opt[[k]])||opt[[k]]<2L)stop(k,' must be at least 2.')
}
ns<-as.integer(strsplit(opt[['sample-sizes']],',',fixed=TRUE)[[1L]])
ss<-strsplit(opt$scenarios,',',fixed=TRUE)[[1L]]
stopifnot(length(ns)>0,all(ns%in%c(100L,200L,500L,1000L,2000L)),all(ss%in%c('S1','S2')))
if(!file.exists(opt$calibration))stop('Export the frozen GS inputs first: python revision/round62/simulations/export_r_calibration62.py')
out<-sim62_fresh_output(opt$output);start<-proc.time()[['elapsed']]
C<-new.env(parent=globalenv());source(file.path(SIM62_WORKSPACE,'round61/recovered_code/simulations/code/simulation_core.R'),local=C)
C$ensure_simulation_kernels()
cal<-read.csv(opt$calibration,stringsAsFactors=FALSE)
archive<-read.csv(file.path(SIM62_WORKSPACE,'round61/work/gs_calibration61/final_verified_results/archived_eta.csv'))
grid<-seq(-1.25,-.015,length.out=50);alphas<-c(.05,.025)
selected<-list();curves<-list();seeds<-list();rawfiles<-character()
# All score and evidence snapshots use complete releases, including shared times.
prepare<-function(data,sc,scheme) {
 u<-C$build_updates(data,sc,if(scheme=='exact')1 else 0,'mixed')
 w<-C$weights_for(u,sc$target_weight);m<-C$hypergeom_mean_var(u$n1,u$n0,u$d)
 U<-C$row_cumsums(w*(u$x-m$mean));V<-C$row_cumsums(w*w*m$var)
 index<-sapply(seq_len(sc$horizon),function(t)rowSums(u$time<=t))
 if(is.null(dim(index)))index<-matrix(index,nrow=nrow(u$time))
 annual<-function(x) {
  result<-matrix(0,nrow=nrow(x),ncol=sc$horizon)
  for(t in seq_len(sc$horizon)){ok<-which(index[,t]>0L);if(length(ok))result[ok,t]<-x[cbind(ok,index[ok,t])]}
  result
 }
 ua<-annual(U);va<-annual(V);z<-matrix(0,nrow=nrow(ua),ncol=ncol(ua));ok<-va>1e-12;z[ok]<-ua[ok]/sqrt(va[ok])
 list(u=u,w=w,annual=annual,U=ua,V=va,Z=z,events=rowSums(u$d),horizon=sc$horizon)
}
paths<-function(obj,eta) {
 inc<-C$table_loge(obj$u$n1,obj$u$n0,obj$u$d,obj$u$x,eta*obj$w)
 le<-C$row_cumsums(inc)
 list(full=le,annual=obj$annual(le),terminal=rowSums(inc))
}
hit<-function(le,times,horizon,alpha) {
 yes<-le>=log(1/alpha);reject<-rowSums(yes)>0L;first<-max.col(yes,ties.method='first')
 stop<-rep(as.numeric(horizon),nrow(le));rr<-which(reject)
 if(length(rr))stop[rr]<-if(is.null(dim(times)))times[first[rr]] else times[cbind(rr,first[rr])]
 list(reject=as.integer(reject),stop=stop)
}
choose<-function(growth,power=NULL) {
 ix<-seq_along(grid)
 if(!is.null(power))ix<-ix[power[ix]==max(power[ix])]
 ix<-ix[growth[ix]==max(growth[ix])]
 ix[which.min(abs(grid[ix]))]
}
new_data<-function(sc,reps,n,scenario,phase,batch) {
 # Fixed global N-grid indices keep streams unchanged when selecting a subset.
 ni<-match(n,c(100L,200L,500L,1000L,2000L));si<-match(scenario,c('S1','S2'))
 seed<-620000000L+ni*10000000L+si*1000000L+phase*100000L+batch
 seeds[[length(seeds)+1L]]<<-data.frame(scenario=scenario,n=n,phase=phase,batch=batch,seed=seed,replicates=reps)
 data<-C$simulate_latent(sc,reps,seed)
 if(isTRUE(opt[['export-subjects']])) {
  subjects<-data.frame(replicate=rep(seq_len(reps),each=n),subject=rep(seq_len(n),reps),group=as.vector(t(data$group)),event=as.vector(t(data$event_time)),censor=as.vector(t(data$last_visit)))
  con<-gzfile(file.path(out,sprintf('subjects_%s_n%d_phase%d_batch%d.csv.gz',scenario,n,phase,batch)),'wt');write.csv(subjects,con,row.names=FALSE);close(con)
 }
 data
}
for(n in ns)for(scenario in ss) {
 si<-match(scenario,c('S1','S2'));sc<-C$SCENARIOS[[si]];sc$n<-n
 cat(scenario,'n=',n,'pilot\n');flush.console()
 terminal<-maximum<-list(exact=list(),interval=list())
 for(first in seq.int(1L,opt$pilot,by=opt$batch)) {
  b<-(first-1L)%/%opt$batch+1L;nr<-min(opt$batch,opt$pilot-first+1L)
  data<-new_data(sc,nr,n,scenario,0L,b)
  for(scheme in c('exact','interval')) {
   obj<-prepare(data,sc,scheme);tt<-mm<-matrix(0,nr,length(grid))
   for(j in seq_along(grid)){z<-paths(obj,grid[j]);tt[,j]<-z$terminal;mm[,j]<-pmax(0,apply(z$full,1,max))}
   terminal[[scheme]][[b]]<-tt;maximum[[scheme]][[b]]<-mm
  }
 }
 choices<-list();cal_cell<-list();archived<-list()
 for(scheme in c('exact','interval')) {
  tt<-do.call(rbind,terminal[[scheme]]);mm<-do.call(rbind,maximum[[scheme]]);growth<-colMeans(tt);gi<-choose(growth)
  saveRDS(list(eta=grid,terminal_loge=tt,maximum_loge=mm),file.path(out,sprintf('pilot_%s_n%d_%s.rds',scenario,n,scheme)),compress='gzip')
  choices[[scheme]]<-list();cal_cell[[scheme]]<-list()
  archived_name<-c('Latency proportional hazards','Pure cure-rate difference')[si]
  ar<-archive[archive$scenario==archived_name&archive$n==n&archive$scheme==scheme,];stopifnot(nrow(ar)==1L);archived[[scheme]]<-ar$eta
  for(alpha in alphas) {
   power<-colMeans(mm>=log(1/alpha));pi<-choose(growth,power);key<-as.character(alpha)
   choices[[scheme]][[key]]<-c(E_growth=grid[gi],E_power=grid[pi])
   cc<-cal[cal$scenario==scenario&cal$n==n&cal$scheme==scheme&cal$alpha==alpha,];cc<-cc[order(cc$time),]
   stopifnot(nrow(cc)==sc$horizon,identical(as.integer(cc$time),seq_len(sc$horizon)),length(unique(cc$critical))==1L)
   cal_cell[[scheme]][[key]]<-cc
   for(objective in c('growth','power')) {
    ix<-if(objective=='growth')gi else pi
    weights<-if(si==1L)c(1,1) else 1/pmax(sc$cure_control+(1-sc$cure_control)*exp(-sc$base_rate*c(if(scheme=='exact')0 else 1,sc$horizon)),.1)
    theta<-grid[ix]*weights
    selected[[length(selected)+1L]]<-data.frame(scenario=scenario,n=n,scheme=scheme,alpha=alpha,objective=objective,eta=grid[ix],
       pilot_mean_terminal_loge=growth[ix],pilot_crossing_probability=power[ix],pilot_reps=opt$pilot,
       theta_lower=min(theta),theta_upper=max(theta),working_odds_lower=exp(min(theta)),working_odds_upper=exp(max(theta)))
   }
   curves[[length(curves)+1L]]<-data.frame(scenario=scenario,n=n,scheme=scheme,alpha=alpha,eta=grid,mean_terminal_loge=growth,
       crossing_probability=power,selected_growth=seq_along(grid)==gi,selected_power=seq_along(grid)==pi)
  }
 }
 for(phase in 1:2) {
  truth<-if(phase==1L)'Null' else 'Alternative';data_sc<-if(phase==1L)C$null_version(sc) else sc
  total<-if(phase==1L&&n==2000L)opt[['large-null']] else opt$evaluation
  frames<-list()
  for(first in seq.int(1L,total,by=opt$batch)) {
   b<-(first-1L)%/%opt$batch+1L;nr<-min(opt$batch,total-first+1L);data<-new_data(data_sc,nr,n,scenario,phase,b)
   for(scheme in c('exact','interval')) {
    obj<-prepare(data,sc,scheme)
    eta_values<-unique(c(unlist(choices[[scheme]]),archived[[scheme]],if(si==1L)log(.7),if(si==2L&&n==100L)-.241836734693878))
    stats<-lapply(eta_values,function(e)paths(obj,e));names(stats)<-as.character(eta_values)
    for(alpha in alphas) {
     etas<-choices[[scheme]][[as.character(alpha)]];cc<-cal_cell[[scheme]][[as.character(alpha)]]
     frame<-data.frame(scenario=scenario,n=n,scheme=scheme,truth=truth,alpha=alpha,replicate=seq.int(first,length.out=nr),
        eta_growth=etas[['E_growth']],eta_power=etas[['E_power']],eta_archived=archived[[scheme]],terminal_z=obj$Z[,sc$horizon],events=obj$events)
     specs<-c(etas,E_archived=archived[[scheme]],if(si==1L)c(E_log07=log(.7)),if(si==2L&&n==100L)c(E_mixed_eta=-.241836734693878))
     for(method in names(specs)) {
      z<-stats[[as.character(specs[[method]])]];v<-hit(z$full,obj$u$time,sc$horizon,alpha)
      frame[[paste0(method,'_reject')]]<-v$reject;frame[[paste0(method,'_stop')]]<-v$stop;frame[[paste0(method,'_terminal')]]<-z$terminal
      if(method%in%c('E_growth','E_power')) {
       v<-hit(z$annual,seq_len(sc$horizon),sc$horizon,alpha);aa<-paste0(method,'_annual')
       frame[[paste0(aa,'_reject')]]<-v$reject;frame[[paste0(aa,'_stop')]]<-v$stop;frame[[paste0(aa,'_terminal')]]<-z$terminal
      }
     }
     gs<-(-obj$Z*matrix(sqrt(cc$information_fraction),nr,sc$horizon,byrow=TRUE)>cc$critical[1])&(obj$V>1e-12)
     yes<-rowSums(gs)>0;frame$GS_reject<-as.integer(yes);frame$GS_stop<-ifelse(yes,max.col(gs,ties.method='first'),sc$horizon)
     frame$Fixed_reject<-as.integer(obj$Z[,sc$horizon]<=qnorm(alpha)&obj$V[,sc$horizon]>1e-12);frame$Fixed_stop<-sc$horizon
     frames[[length(frames)+1L]]<-frame
    }
   }
  }
  raw<-data.table::rbindlist(frames,fill=TRUE);path<-file.path(out,sprintf('evaluation_%s_n%d_%s.csv.gz',scenario,n,tolower(truth)))
  con<-gzfile(path,'wt');write.csv(raw,con,row.names=FALSE);close(con);rawfiles<-c(rawfiles,path)
  cat(scenario,n,truth,total,'completed\n');flush.console()
 }
}
# Save paired raw decisions first; summarize without treating methods as independent.
raw<-data.table::rbindlist(lapply(rawfiles,function(p)read.csv(gzfile(p),check.names=FALSE)),fill=TRUE)
summary<-pairs<-cross<-list();keys<-c('scenario','n','scheme','truth','alpha')
groups<-unique(raw[,..keys]);methods<-c('E_growth','E_power','E_growth_annual','E_power_annual','GS','Fixed','E_archived','E_log07','E_mixed_eta')
contrasts<-list(c('E_power','E_growth'),c('E_power','GS'),c('E_growth','GS'),c('E_power_annual','GS'),c('E_growth_annual','GS'),c('E_power','E_power_annual'),c('E_growth','E_growth_annual'),c('E_power','Fixed'),c('E_growth','Fixed'),c('GS','Fixed'),c('E_archived','E_growth'),c('E_mixed_eta','E_archived'),c('E_log07','E_growth'))
wilson<-function(k,n){z<-qnorm(.975);p<-k/n;den<-1+z*z/n;mid<-(p+z*z/(2*n))/den;half<-z*sqrt(p*(1-p)/n+z*z/(4*n*n))/den;c(mid-half,mid+half)}
for(i in seq_len(nrow(groups))) {
 key<-groups[i];g<-raw[key,on=keys];nn<-nrow(g)
 for(method in methods) {
  rej<-g[[paste0(method,'_reject')]];if(is.null(rej)||all(is.na(rej)))next
  st<-g[[paste0(method,'_stop')]];p<-mean(rej);ci<-wilson(sum(rej),nn);term<-g[[paste0(method,'_terminal')]]
  summary[[length(summary)+1L]]<-cbind(as.data.frame(key),data.frame(procedure=method,replicates=nn,crossings=sum(rej),probability=p,mcse=sqrt(p*(1-p)/nn),wilson_lower=ci[1],wilson_upper=ci[2],mean_capped_stop=mean(st),stop_mcse=sd(st)/sqrt(nn),median_stop_given_reject=if(any(rej==1L))median(st[rej==1L]) else NA_real_,mean_terminal_loge=if(is.null(term))NA_real_ else mean(term)))
 }
 for(ab in contrasts) {
  a<-g[[paste0(ab[1],'_reject')]];if(is.null(a)||all(is.na(a)))next
  d<-a-g[[paste0(ab[2],'_reject')]];ds<-g[[paste0(ab[1],'_stop')]]-g[[paste0(ab[2],'_stop')]];se<-sd(d)/sqrt(nn);diff<-mean(d)
  pairs[[length(pairs)+1L]]<-cbind(as.data.frame(key),data.frame(contrast=paste(ab,collapse=' minus '),replicates=nn,difference=diff,paired_mcse=se,normal_lower=diff-1.96*se,normal_upper=diff+1.96*se,disagreements=sum(d!=0),mean_stop_difference=mean(ds),stop_difference_mcse=sd(ds)/sqrt(nn)))
 }
 if(key$scheme=='exact') {
  k<-as.list(key);k$scheme<-'interval';b<-raw[data.table::as.data.table(k),on=keys];g<-g[order(replicate)];b<-b[order(replicate)];stopifnot(identical(g$replicate,b$replicate))
  for(method in methods) {
   a<-g[[paste0(method,'_reject')]];if(is.null(a)||all(is.na(a)))next
   d<-a-b[[paste0(method,'_reject')]];ds<-g[[paste0(method,'_stop')]]-b[[paste0(method,'_stop')]]
   cross[[length(cross)+1L]]<-cbind(as.data.frame(key[,!"scheme"]),data.frame(contrast=paste0(method,': exact minus interval'),replicates=nn,difference=mean(d),paired_mcse=sd(d)/sqrt(nn),mean_stop_difference=mean(ds),stop_difference_mcse=sd(ds)/sqrt(nn)))
  }
 }
}
for(name in c('summary','pairs','cross','selected','curves','seeds')) {
 target<-switch(name,pairs='paired_differences',cross='paired_exact_interval',selected='selected_eta',curves='pilot_curves',seeds='seed_ledger',name)
 write.csv(data.table::rbindlist(get(name),fill=TRUE),file.path(out,paste0(target,'.csv')),row.names=FALSE)
}
sha<-function(p)digest::digest(file=p,algo='sha256',serialize=FALSE)
receipt<-list(scope='Fresh native R primary independent-pilot experiment; independent R RNG, not a replay of frozen Python evaluation paths.',R=R.version.string,Rcpp=as.character(packageVersion('Rcpp')),RNG="L'Ecuyer-CMRG/Inversion/Rejection",pilot=opt$pilot,evaluation=opt$evaluation,large_null=opt[['large-null']],batch=opt$batch,sample_sizes=ns,scenarios=ss,alphas=alphas,grid=grid,replicate_rows=nrow(raw),elapsed_seconds=proc.time()[['elapsed']]-start,
 source_sha256=sha(gsub('~+~',' ',sub('^--file=','',file_arg),fixed=TRUE)),core_sha256=sha(file.path(C$SIMULATION_CODE_DIR,'simulation_core.R')),kernel_sha256=sha(file.path(C$SIMULATION_CODE_DIR,'simulation_kernels.cpp')),calibration_csv_sha256=sha(opt$calibration),seed_ledger_sha256=sha(file.path(out,'seed_ledger.csv')),
 uncertainty='Evaluation errors condition on the realized independent pilot, frozen information fractions and frozen GS calibration; repeated selection/calibration variability excluded.',
 tie_rule='Maximum crossing count, then maximum mean terminal log evidence, then smallest absolute eta; growth selection omits the crossing criterion.')
jsonlite::write_json(receipt,file.path(out,'design_and_validation.json'),auto_unbox=TRUE,pretty=TRUE,digits=17)
writeLines(c(R.version.string,capture.output(sessionInfo())),file.path(out,'runtime.txt'))
cat('Completed',nrow(raw),'replicate rows in',receipt$elapsed_seconds,'seconds\n')
