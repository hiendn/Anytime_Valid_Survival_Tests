#!/usr/bin/env Rscript
# Independent native-R aggregation of the supplied revision-62 decisions.
# No latent data are generated and no frozen result is overwritten.
file_arg <- grep('^--file=', commandArgs(FALSE), value=TRUE)[[1L]]
source(file.path(dirname(normalizePath(gsub('~+~',' ',sub('^--file=', '', file_arg),fixed=TRUE))), 'simulation_cli62.R'))
opt <- sim62_args(list(output=file.path(SIM62_HERE,'verification_new','native_saved_results.json')))
if (!requireNamespace('jsonlite', quietly=TRUE)) stop('Install jsonlite to write the receipt.', call.=FALSE)
R <- file.path(SIM62_HERE,'results')
P <- file.path(SIM62_HERE,'..','prospective_results')
summary <- read.csv(file.path(R,'summary.csv'),check.names=FALSE)
pairs <- read.csv(file.path(R,'paired_differences.csv'),check.names=FALSE)
cross <- read.csv(file.path(R,'paired_exact_interval.csv'),check.names=FALSE)
selected <- read.csv(file.path(R,'selected_eta.csv'),check.names=FALSE)
curves <- read.csv(file.path(R,'pilot_curves.csv'),check.names=FALSE)
max_error <- 0; checks <- 0L; rows_checked <- 0L
check <- function(got,want,label,tol=1e-10) {
  if (length(got)!=length(want) || any(is.na(got)!=is.na(want))) stop('Shape/NA mismatch: ',label)
  err <- if (any(!is.na(got))) max(abs(got[!is.na(got)]-want[!is.na(want)])) else 0
  if (!is.finite(err) || err>tol) stop('Mismatch: ',label,' error=',err)
  max_error <<- max(max_error,err); checks <<- checks+length(got)
}
wilson <- function(x) {
  n<-length(x);p<-mean(x);z<-qnorm(.975);den<-1+z*z/n
  mid<-(p+z*z/(2*n))/den;half<-z*sqrt(p*(1-p)/n+z*z/(4*n*n))/den
  c(mid-half,mid+half)
}
match_rows <- function(frame,key) {
  keep <- rep(TRUE,nrow(frame))
  for(k in names(key))keep <- keep & frame[[k]]==key[[k]]
  frame[keep,,drop=FALSE]
}
for(path in sort(list.files(R,'^evaluation_.*[.]csv[.]gz$',full.names=TRUE))) {
  raw<-read.csv(gzfile(path),check.names=FALSE);rows_checked<-rows_checked+nrow(raw)
  keys<-unique(raw[c('scenario','n','scheme','truth','alpha')])
  stopifnot(!anyDuplicated(raw[c('scenario','n','scheme','truth','alpha','replicate')]))
  for(i in seq_len(nrow(keys))) {
    key<-as.list(keys[i,]);g<-match_rows(raw,key);g<-g[order(g$replicate),]
    stopifnot(identical(as.integer(g$replicate),seq_len(nrow(g))))
    nn<-nrow(g);ss<-match_rows(summary,key)
    for(j in seq_len(nrow(ss))) {
      r<-ss[j,];rej<-g[[paste0(r$procedure,'_reject')]];st<-g[[paste0(r$procedure,'_stop')]]
      p<-mean(rej);ci<-wilson(rej)
      check(c(nn,sum(rej),p,sqrt(p*(1-p)/nn),ci,mean(st),sd(st)/sqrt(nn)),
            as.numeric(r[c('replicates','crossings','probability','mcse','wilson_lower','wilson_upper','mean_capped_stop','stop_mcse')]),paste('summary',basename(path),r$procedure))
      term<-g[[paste0(r$procedure,'_terminal')]]
      if(!is.null(term))check(mean(term),r$mean_terminal_loge,paste('terminal',r$procedure))
    }
    pp<-match_rows(pairs,key)
    for(j in seq_len(nrow(pp))) {
      r<-pp[j,];names<-strsplit(r$contrast,' minus ',fixed=TRUE)[[1L]]
      d<-g[[paste0(names[1],'_reject')]]-g[[paste0(names[2],'_reject')]]
      ds<-g[[paste0(names[1],'_stop')]]-g[[paste0(names[2],'_stop')]]
      check(c(mean(d),sd(d)/sqrt(nn),sum(d!=0),mean(ds),sd(ds)/sqrt(nn)),
            as.numeric(r[c('difference','paired_mcse','disagreements','mean_stop_difference','stop_difference_mcse')]),paste('paired',r$contrast))
    }
    if(key$scheme=='exact') {
      key$scheme<-'interval';b<-match_rows(raw,key);b<-b[order(b$replicate),];stopifnot(identical(g$replicate,b$replicate))
      key$scheme<-NULL;qq<-match_rows(cross,key)
      for(j in seq_len(nrow(qq))) {
        r<-qq[j,];method<-strsplit(r$contrast,':',fixed=TRUE)[[1L]][1]
        d<-g[[paste0(method,'_reject')]]-b[[paste0(method,'_reject')]]
        ds<-g[[paste0(method,'_stop')]]-b[[paste0(method,'_stop')]]
        check(c(mean(d),sd(d)/sqrt(nn),mean(ds),sd(ds)/sqrt(nn)),
              as.numeric(r[c('difference','paired_mcse','mean_stop_difference','stop_difference_mcse')]),paste('cross scheme',method))
      }
    }
  }
}
for(i in seq_len(nrow(selected))) {
  r<-selected[i,];g<-match_rows(curves,as.list(r[c('scenario','n','scheme','alpha')]))
  ix<-seq_len(nrow(g))
  if(r$objective=='power')ix<-ix[g$crossing_probability[ix]==max(g$crossing_probability[ix])]
  ix<-ix[g$mean_terminal_loge[ix]==max(g$mean_terminal_loge[ix])]
  ix<-ix[which.min(abs(g$eta[ix]))]
  check(c(g$eta[ix],g$mean_terminal_loge[ix],g$crossing_probability[ix]),
        as.numeric(r[c('eta','pilot_mean_terminal_loge','pilot_crossing_probability')]),'full selection tie rule')
}
# Recompute the companion prospective, continuation and binning summaries in R.
prospective_rows<-0L
for(study in c('prospective','continuation','binning')) {
  raw<-read.csv(gzfile(file.path(P,paste0(study,'_replicates.csv.gz'))),check.names=FALSE)
  ss<-read.csv(file.path(P,paste0(study,'_summary.csv')),check.names=FALSE)
  fields<-switch(study,prospective=c('n','alternative','miss','alpha'),continuation=c('n','alternative','alpha'),binning=c('n','mechanism','alpha'))
  for(i in seq_len(nrow(ss))) {
    r<-ss[i,];g<-match_rows(raw,as.list(r[fields]));nn<-nrow(g);rej<-as.numeric(as.logical(g$cross));p<-mean(rej);ci<-wilson(rej)
    target<-if(study=='continuation')'continuation_crossing' else 'crossing'
    check(c(nn,p,sqrt(p*(1-p)/nn),ci),as.numeric(r[c('replicates',target,'mcse','lower','upper')]),paste(study,'frequency'))
    if(study=='prospective')check(c(mean(g$stop),mean(g$events),mean(g$informative_events),mean(g$informative_comparisons)),
       as.numeric(r[c('mean_stop','mean_events','mean_informative_events','mean_informative_tables')]),'prospective means')
    if(study=='continuation') {
      initial<-as.numeric(as.logical(g$initial_cross));d<-rej-initial
      check(c(mean(initial),mean(d),sd(d)/sqrt(nn),mean(g$studies),mean(g$enrolled),mean(g$duration)),
         as.numeric(r[c('initial_crossing','gain','paired_mcse','mean_studies','mean_enrolled','mean_calendar_duration')]),'continuation means')
      last_stop<-g$duration-10*(g$studies-1)
      entered<-g$n*(g$studies-1)+(g$n%/%5)*vapply(last_stop,function(t)sum(c(0,.5,1,1.5,2)<=t),integer(1))
      check(entered,g$enrolled,'actual entrant identity',0)
    }
  }
  prospective_rows<-prospective_rows+nrow(raw)
}
stopifnot(rows_checked==1120000L,nrow(summary)==608L,nrow(pairs)==928L,nrow(cross)==304L,nrow(selected)==80L)
report<-list(status='passed',scope='Independent R reaggregation of frozen saved decisions and pilot-curve selection; no new simulated datasets or same-seed replay.',
 R=R.version.string,primary_scheme_alpha_rows=rows_checked,summary_rows=nrow(summary),within_scheme_pairs=nrow(pairs),cross_scheme_pairs=nrow(cross),selection_rows=nrow(selected),
 companion_replicate_rows=prospective_rows,numeric_comparisons=checks,maximum_absolute_error=max_error,tolerance=1e-10,
 actual_entrant_identity_exact=TRUE,full_selection_tie_rule_verified=TRUE)
dir.create(dirname(opt$output),recursive=TRUE,showWarnings=FALSE)
jsonlite::write_json(report,opt$output,pretty=TRUE,auto_unbox=TRUE,digits=17)
print(report)
