#!/usr/bin/env Rscript
# Native base-R reconstruction of the November CAV descriptive replay.
# No clinical assumptions are established by this numerical reproduction.
argv <- commandArgs(TRUE)
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)[1L])
script <- gsub('~+~',' ',script,fixed=TRUE)
root <- dirname(normalizePath(script, mustWork=TRUE))
out <- file.path(root, 'results_R')
compare <- TRUE
while(length(argv)) {
  if(argv[1L]=='--output-dir' && length(argv)>=2L) {
    out <- argv[2L]; argv <- argv[-c(1L,2L)]
  } else if(argv[1L]=='--no-compare') {
    compare <- FALSE; argv <- argv[-1L]
  } else stop('Usage: Rscript run_clinical_R62.R [--output-dir DIR] [--no-compare]')
}
if(normalizePath(out,mustWork=FALSE)==normalizePath(file.path(root,'results'),mustWork=TRUE))
  stop('Use a fresh output directory; the archived results directory is protected.')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
out <- normalizePath(out, mustWork=TRUE)
start <- proc.time()[['elapsed']]
invisible(Sys.setlocale('LC_COLLATE','C'))
load(file.path(root,'data/msmdata_1.8.2.rda'))
stopifnot(nrow(cav)==2846L, nrow(psor)==806L)
cav <- cav[order(cav$PTNUM,cav$years,method='radix'),]
base <- cav[!duplicated(cav$PTNUM),]
base <- base[base$pdiag %in% c('IDC','IHD'),]
stopifnot(all(base$state==1),all(base$years==0),
          all(complete.cases(base[,c('age','dage','sex','pdiag')])))
base$weight_band <- paste(ifelse(base$sex==1,'female','male'),
  ifelse(base$age<45,'<45',ifelse(base$age<55,'45--54','55+')),
  ifelse(base$dage<30,'<30','30+'),sep=' | ')
base$group <- as.integer(base$pdiag=='IHD')
bands <- sort(unique(base$weight_band),method='radix')
nb <- table(base$weight_band)
intervals <- endpoints <- list(); k <- 0L
for(i in seq_len(nrow(base))) {
  b <- base[i,]; r <- cav[cav$PTNUM==b$PTNUM,]
  time <- 0; outcome <- 'censored'; completed <- 0L
  if(nrow(r)>1L) for(j in 2:nrow(r)) {
    if(r$state[j]==4L) {outcome <- 'death_before_CAV'; break}
    stopifnot(r$state[j] %in% 1:3)
    event <- as.integer(r$state[j] %in% 2:3)
    k <- k+1L; completed <- completed+1L; time <- r$years[j]
    intervals[[k]] <- data.frame(id=b$PTNUM,group=b$group,left=r$years[j-1L],
       right=time,event=event,weight_band=b$weight_band)
    if(event==1L) {outcome <- 'CAV';break}
  }
  endpoints[[i]] <- data.frame(id=b$PTNUM,group=b$group,weight_band=b$weight_band,
    outcome=outcome,time=time,event=as.integer(outcome=='CAV'),completed_intervals=completed)
}
intervals <- do.call(rbind,intervals); endpoints <- do.call(rbind,endpoints)
stopifnot(nrow(base)==583L,nrow(intervals)==1477L,sum(intervals$event)==214L,
          all(intervals$right>intervals$left),!anyDuplicated(intervals$id[intervals$event==1L]))
write_csv <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na='')
write_csv(endpoints,'cav_subject_endpoints_R62.csv')
write_csv(intervals,'cav_raw_intervals_R62.csv')
eta <- c(-log(2),-log(1.5),log(1.5),log(2))
codes <- c('LR','GB','PP','FH','GT')
lse <- function(x) {a <- max(x);a+log(sum(exp(x-a)))}
log_factor <- function(n1,n0,d,x,u) {
  yy <- seq.int(max(0L,d-n0),min(d,n1))
  if(length(yy)==1L || u==0) return(0)
  lp <- dhyper(yy,n1,n0,d,log=TRUE)
  lp <- lp-lse(lp)
  u*x-lse(lp+u*yy)
}
key <- function(x,cols) {
  z <- lapply(x[cols],function(v) {
    if(is.numeric(v)) sprintf('%.12g',v) else {
      v <- as.character(v);v[toupper(v)=='TRUE'] <- 'TRUE';v[toupper(v)=='FALSE'] <- 'FALSE';v
    }
  })
  do.call(paste,c(z,sep=';'))
}
checks <- list(); ci <- 0L
compare_csv <- function(actual, filename, keys, columns=NULL,tol=1e-9) {
  if(!compare) return(invisible(NULL))
  ref <- read.csv(file.path(root,'results',filename),stringsAsFactors=FALSE,check.names=FALSE)
  akey <- key(actual,keys); rkey <- key(ref,keys)
  stopifnot(!anyDuplicated(akey),!anyDuplicated(rkey),length(akey)==length(rkey))
  idx <- match(rkey,akey);stopifnot(!anyNA(idx))
  actual <- actual[idx,,drop=FALSE]
  if(is.null(columns)) columns <- intersect(names(actual),names(ref))
  largest <- 0; count <- 0L
  for(col in columns) {
    a <- actual[[col]]; b <- ref[[col]]
    stopifnot(identical(is.na(a),is.na(b)))
    use <- !is.na(b)
    if(is.numeric(a) && is.numeric(b)) {
      err <- if(any(use)) max(abs(a[use]-b[use])) else 0
      if(!is.finite(err) || err>tol) stop(sprintf('%s: %s error %.15g > %.15g',filename,col,err,tol))
      largest <- max(largest,err)
    } else stopifnot(identical(toupper(as.character(a[use])),toupper(as.character(b[use]))))
    count <- count+sum(use)
  }
  ci <<- ci+1L;checks[[ci]] <<- data.frame(file=filename,rows=nrow(ref),values=count,max_abs_error=largest)
}
make_cells <- function(q) {
  x <- intervals
  x$left_bin <- round(x$left/q);x$right_bin <- round(x$right/q)
  omitted <- x[x$right_bin<=x$left_bin,]
  stopifnot(!any(omitted$event))
  x <- x[x$right_bin>x$left_bin,]
  stopifnot(!anyDuplicated(x[,c('id','right_bin')]))
  groups <- split(seq_len(nrow(x)),key(x,c('right_bin','left_bin','weight_band')))
  cc <- do.call(rbind,lapply(groups,function(ii) {
    z <- x[ii,]
    data.frame(right_bin=z$right_bin[1],left_bin=z$left_bin[1],weight_band=z$weight_band[1],
      n=nrow(z),n1=sum(z$group),d=sum(z$event),x=sum(z$group*z$event),
      actual_right_max=max(z$right),actual_left_min=min(z$left),actual_left_max=max(z$left),
      actual_right_min=min(z$right),n0=sum(1L-z$group))
  }))
  rownames(cc) <- NULL
  cc <- cc[order(cc$right_bin,cc$left_bin,cc$weight_band,method='radix'),]
  cc$rounded_left <- q*cc$left_bin;cc$rounded_right <- q*cc$right_bin
  cc$look_time <- q*(cc$right_bin+.5)
  cc$baseline_n <- as.numeric(nb[cc$weight_band])
  cc$variance <- ifelse(cc$n>1L,cc$d*cc$n0*cc$n1*(cc$n-cc$d)/(cc$n^2*pmax(cc$n-1,1)),0)
  cc$informative <- cc$variance>0;cc$update_id <- seq_len(nrow(cc));cc$q <- q
  stopifnot(all(cc$look_time+1e-10>=cc$actual_right_max))
  list(cells=cc,retained=nrow(x),omitted=nrow(omitted))
}
make_endpoint_releases <- function(q,delay) {
  ep <- endpoints[,c('id','weight_band','time','event','outcome')]
  ep$disclosure_time <- ep$time
  if(delay) {
    deaths <- cav[cav$state==4,];dt <- setNames(deaths$years,deaths$PTNUM)
    ii <- ep$outcome=='death_before_CAV';ep$disclosure_time[ii] <- dt[as.character(ep$id[ii])]
  }
  ep$release_bin <- round(ep$disclosure_time/q)
  ep$release_time <- q*(ep$release_bin+.5)
  stopifnot(all(ep$release_time>=ep$disclosure_time-1e-10),!anyDuplicated(ep$id))
  ep
}
make_history <- function(cc,ep,q) {
  histories <- list();j <- 0L
  for(rb in sort(unique(cc$right_bin))) {
    known <- ep[ep$release_bin<rb,]
    stopifnot(all(known$release_time<q*(rb+.5)-1e-10))
    frontier <- q*(rb-.5)
    for(b in bands) {
      g <- known[known$weight_band==b,];N <- as.numeric(nb[b]);s <- 1
      stopifnot(all(g$time<=frontier+1e-10))
      for(t in sort(unique(g$time[g$event==1L]))) {
        risk <- N-sum(g$time<t); d <- sum(g$time==t & g$event==1L)
        stopifnot(risk>=d,d>0L);s <- s*(1-d/risk)
      }
      j <- j+1L;histories[[j]] <- data.frame(weight_band=b,survival_before=s,
        baseline_n=N,disclosed_endpoints=nrow(g),disclosed_events=sum(g$event),
        disclosed_censors=sum(g$event==0L),admin_censored=N-nrow(g),frontier=frontier,
        look_time=q*(rb+.5),right_bin=rb,
        latest_disclosure_time=if(nrow(known)) max(known$release_time) else -1)
    }
  }
  do.call(rbind,histories)
}
make_paths <- function(cc,q,floor,delay,save_factors) {
  pr <- fr <- list(); pi <- fi <- 0L
  times <- sort(unique(cc$look_time))
  for(code in codes) {
    log_components <- rep(0,length(eta))
    for(t in times) {
      for(j in which(cc$look_time==t)) {
        w <- cc[[paste0('w_',code)]][j]
        lf <- vapply(eta*w,function(u) log_factor(cc$n1[j],cc$n0[j],cc$d[j],cc$x[j],u),numeric(1))
        log_components <- log_components+lf
        if(save_factors) {
          fi <- fi+1L;fr[[fi]] <- data.frame(q=q,weight=code,update_id=cc$update_id[j],look_time=t,
            component=0:3,eta=eta,weight_value=w,eta_weight=eta*w,odds_ratio=exp(eta*w),
            log_factor=lf,factor=exp(lf),floor=floor,delay_death=delay)
        }
      }
      le <- lse(log_components)-log(length(eta))
      pi <- pi+1L;pr[[pi]] <- data.frame(weight=code,look_time=t,log_e=le,e=exp(le),
        q=q,floor=floor,delay_death=delay)
    }
  }
  pp <- do.call(rbind,pr)
  lr <- pp[pp$weight=='LR',];gt <- pp[pp$weight=='GT',]
  lr$weight <- 'LR--GT';lr$log_e <- mapply(function(a,b)lse(c(a,b))-log(2),lr$log_e,gt$log_e)
  lr$e <- exp(lr$log_e);pp <- rbind(pp,lr)
  summaries <- lapply(c(codes,'LR--GT'),function(w) {
    g <- pp[pp$weight==w,];im <- which.max(g$e);mx <- g$e[im];cross <- which(g$e>=20)
    data.frame(weight=w,max_e=max(1,mx),max_time=if(mx>=1)g$look_time[im] else 0,
      terminal_e=tail(g$e,1),terminal_time=tail(g$look_time,1),
      first_crossing_20=if(length(cross))g$look_time[cross[1L]] else NA_real_,
      q=q,floor=floor,delay_death=delay)
  })
  list(paths=pp,summaries=do.call(rbind,summaries),factors=if(save_factors)do.call(rbind,fr) else NULL)
}
all_paths <- all_summaries <- all_ranges <- diagnostics <- information <- list()
kk <- rr <- dd <- 0L
max_null_mean_error <- max_degenerate_error <- 0
null_checks <- 0L
for(q in c(.1,.25,.5)) {
  made <- make_cells(q);cc0 <- made$cells
  compare_csv(cc0,sprintf('cav_original_cells_q%g.csv',q),c('update_id'))
  information[[length(information)+1L]] <- data.frame(q=q,retained_intervals=made$retained,
    omitted_zero_width_negative=made$omitted,comparisons=nrow(cc0),looks=length(unique(cc0$look_time)),
    informative_comparisons=sum(cc0$informative),events=sum(cc0$d),
    informative_events=sum(cc0$d[cc0$informative]),uninformative_events=sum(cc0$d[!cc0$informative]))
  for(delay in c(FALSE,TRUE)) {
    suffix <- if(delay)'death_delayed' else 'endpoint_replay'
    ep <- make_endpoint_releases(q,delay)
    compare_csv(ep,sprintf('cav_endpoint_releases_q%g_%s.csv',q,suffix),'id')
    hist <- make_history(cc0,ep,q)
    compare_csv(hist,sprintf('cav_km_history_q%g_%s.csv',q,suffix),c('right_bin','weight_band'))
    write_csv(hist,sprintf('cav_km_history_R_q%g_%s.csv',q,suffix))
    cc <- cc0
    idx <- match(key(cc,c('right_bin','weight_band')),key(hist,c('right_bin','weight_band')))
    stopifnot(!anyNA(idx));cc$survival_before <- hist$survival_before[idx]
    for(floor in c(.5,.25)) {
      cc$w_LR <- 1;cc$w_GB <- cc$n/cc$baseline_n;cc$w_PP <- cc$survival_before
      cc$w_FH <- 1-cc$survival_before;cc$w_GT <- floor/pmax(cc$survival_before,floor)
      ws <- as.matrix(cc[paste0('w_',codes)])
      stopifnot(all(ws>=0),all(ws<=1+1e-12),max(abs(eta))*max(ws)<=log(2)+1e-12)
      z <- make_paths(cc,q,floor,delay,save_factors=floor==.5)
      kk <- kk+1L;all_paths[[kk]] <- z$paths;all_summaries[[kk]] <- z$summaries
      for(code in codes) for(scope in c('all','informative')) {
        w <- cc[[paste0('w_',code)]][if(scope=='all')rep(TRUE,nrow(cc)) else cc$informative]
        tilts <- abs(outer(eta,w));nonzero <- tilts[tilts>0]
        rr <- rr+1L;all_ranges[[rr]] <- data.frame(q=q,floor=floor,delay_death=delay,weight=code,
          scope=scope,min_weight=min(w),max_weight=max(w),min_eta_weight=min(eta)*max(w),
          max_eta_weight=max(eta)*max(w),min_odds_ratio=exp(min(eta)*max(w)),
          max_odds_ratio=exp(max(eta)*max(w)),min_abs_nonzero_eta_weight=if(length(nonzero))min(nonzero) else 0)
      }
      if(floor==.5) {
        compare_csv(cc,sprintf('cav_revised_cells_q%g_%s.csv',q,suffix),'update_id')
        compare_csv(z$factors,sprintf('cav_revised_factors_q%g_%s.csv',q,suffix),c('weight','update_id','component'))
        write_csv(cc,sprintf('cav_revised_cells_R_q%g_%s.csv',q,suffix))
        write_csv(z$factors,sprintf('cav_revised_factors_R_q%g_%s.csv',q,suffix))
        dd <- dd+1L;diagnostics[[dd]] <- data.frame(q=q,delay_death=delay,
          informative_GT_at_bound=sum(cc$informative & cc$survival_before<=floor),
          informative_PP_zero=sum(cc$informative & cc$survival_before==0),
          min_informative_survival=min(cc$survival_before[cc$informative]),
          max_informative_survival=max(cc$survival_before[cc$informative]))
      }
      # Enumerate every conditional support at the observed margins and tilts.
      for(j in seq_len(nrow(cc))) {
        yy <- seq.int(max(0,cc$d[j]-cc$n0[j]),min(cc$d[j],cc$n1[j]))
        lp <- dhyper(yy,cc$n1[j],cc$n0[j],cc$d[j],log=TRUE);lp <- lp-lse(lp)
        for(w in ws[j,]) for(u in eta*w) {
          factors <- exp(u*yy-lse(lp+u*yy))
          err <- abs(sum(exp(lp)*factors)-1)
          max_null_mean_error <- max(max_null_mean_error,err);null_checks <- null_checks+1L
          if(length(yy)==1L)max_degenerate_error <- max(max_degenerate_error,abs(factors-1))
        }
      }
    }
  }
}
pp <- do.call(rbind,all_paths);ss <- do.call(rbind,all_summaries);ranges <- do.call(rbind,all_ranges)
diag <- do.call(rbind,diagnostics);info <- do.call(rbind,information)
compare_csv(pp,'cav_revised_paths62.csv',c('q','floor','delay_death','weight','look_time'))
compare_csv(ss,'cav_revised_summaries62.csv',c('q','floor','delay_death','weight'))
compare_csv(ranges,'cav_revised_tilt_ranges62.csv',c('q','floor','delay_death','weight','scope'))
compare_csv(diag,'cav_revised_weight_diagnostics62.csv',c('q','delay_death'))
compare_csv(info,'cav_information62.csv','q')
stopifnot(max_null_mean_error<3e-12,max_degenerate_error==0)
write_csv(pp,'cav_revised_paths_R62.csv');write_csv(ss,'cav_revised_summaries_R62.csv')
write_csv(ranges,'cav_revised_tilt_ranges_R62.csv');write_csv(diag,'cav_revised_weight_diagnostics_R62.csv')
write_csv(info,'cav_information_R62.csv')
checks <- if(length(checks))do.call(rbind,checks) else data.frame()
write_csv(checks,'comparison_checks_R62.csv')
receipt <- sprintf(paste0('{\n  "passed": true,\n  "compared_with_archive": %s,\n',
 '  "comparison_files": %d,\n  "compared_values": %d,\n  "maximum_absolute_archive_error": %.17g,\n',
 '  "conditional_support_checks": %d,\n  "maximum_conditional_mean_error": %.17g,\n',
 '  "zero_variance_factor_error": %.17g,\n  "path_rows": %d,\n  "summary_rows": %d,\n',
 '  "seconds": %.6f,\n  "R_version": "%s"\n}\n'),
 if(compare)'true' else 'false',nrow(checks),if(nrow(checks))sum(checks$values) else 0L,
 if(nrow(checks))max(checks$max_abs_error) else 0,null_checks,max_null_mean_error,max_degenerate_error,
 nrow(pp),nrow(ss),proc.time()[['elapsed']]-start,R.version.string)
writeLines(receipt,file.path(out,'verification_R62.json'))
writeLines(c(capture.output(sessionInfo()),paste('Command:',paste(commandArgs(FALSE),collapse=' '))),
 file.path(out,'session_R62.txt'))
cat(receipt)
cat('\nPrimary q=0.25, floor=0.5, endpoint replay:\n')
print(ss[ss$q==.25 & ss$floor==.5 & !ss$delay_death,],row.names=FALSE)
