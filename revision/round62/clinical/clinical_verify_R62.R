# Independent base-R raw-data, table, likelihood-factor and pre-release KM check.
# Reads the pinned msm 1.8.2 object directly; no msm or external R package needed.
args <- commandArgs(TRUE)
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)[1L])
script <- gsub('~+~',' ',script,fixed=TRUE)
root <- dirname(normalizePath(script,mustWork=TRUE))
output_dir <- NULL
if(length(args) && !startsWith(args[1L],'--')) {root <- args[1L];args <- args[-1L]}
while(length(args)) {
  if(args[1L]=='--output-dir' && length(args)>=2L) {
    output_dir <- args[2L];args <- args[-c(1L,2L)]
  } else stop('Usage: Rscript clinical_verify_R62.R [INPUT_ROOT] [--output-dir DIR]')
}
root <- normalizePath(root,mustWork=TRUE)
if(is.null(output_dir)) output_dir <- file.path(root,'results_R_checks')
if(normalizePath(output_dir,mustWork=FALSE)==normalizePath(file.path(root,'results'),mustWork=TRUE))
  stop('Use a fresh output directory; the archived results directory is protected.')
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
output_dir <- normalizePath(output_dir,mustWork=TRUE)
load(file.path(root,'data/msmdata_1.8.2.rda'))
stopifnot(nrow(cav)==2846L,nrow(psor)==806L)
stopifnot(!anyDuplicated(cav[,c('PTNUM','years')]),!anyDuplicated(psor[,c('ptnum','months')]))
errors <- data.frame(check=character(),max_error=numeric(),checks=integer())
record <- function(name, err, n=1L,tol=1e-10) {
  stopifnot(is.finite(err),err<=tol)
  errors <<- rbind(errors,data.frame(check=name,max_error=err,checks=n))
}
for(nam in c('cav','psor')) {
  r <- get(nam);p <- read.csv(file.path(root,paste0('data/',nam,'_msm_1.8.2.csv')),na.strings=c('','NA'))
  e <- 0
  for(k in names(r)) {
    if(is.numeric(r[[k]])) e <- max(e,max(abs(r[[k]]-p[[k]]),na.rm=TRUE))
    else stopifnot(identical(as.character(r[[k]]),as.character(p[[k]])))
  }
  record(paste0(nam,'_raw_export'),e,nrow(r)*ncol(r))
}
pp <- split(psor,psor$ptnum)
runs <- unlist(lapply(pp,function(z) rle(z$state)$lengths))
unch <- vapply(pp,function(z)length(unique(z$state))==1,logical(1))
stopifnot(max(runs)==2L,sum(unch)==174L,all(vapply(pp[unch],nrow,integer(1))==2L))
basep <- psor[!duplicated(psor$ptnum),]
eligiblep <- basep$ptnum[basep$state==1 & !is.na(basep$ollwsdrt)]
ee <- pp[as.character(eligiblep)]
nonprog <- vapply(ee,function(z)all(z$state==1),logical(1))
stopifnot(length(ee)==185L,sum(nonprog)==113L,all(vapply(ee[nonprog],nrow,integer(1))==2L))
record('psor_record_structure',0,length(pp))

cav <- cav[order(cav$PTNUM,cav$years),]
base <- cav[!duplicated(cav$PTNUM),]
base <- base[base$pdiag %in% c('IDC','IHD'),]
bands <- function(x) paste(ifelse(x$sex==1,'female','male'),
                    ifelse(x$age<45,'<45',ifelse(x$age<55,'45--54','55+')),
                    ifelse(x$dage<30,'<30','30+'),sep=' | ')
base$weight_band <- bands(base)
base$group <- as.integer(base$pdiag=='IHD')
nn <- table(base$weight_band)
ints <- list();eps <- list();z <- 0L
for(i in seq_len(nrow(base))) {
  bb <- base[i,];rr <- cav[cav$PTNUM==bb$PTNUM,]
  et <- 0;ev <- 0L;type <- 'censored'
  if(nrow(rr)>1) for(k in 2:nrow(rr)) {
    if(rr$state[k]==4) {type <- 'death_before_CAV';break}
    z <- z+1L;ev <- as.integer(rr$state[k] %in% 2:3);et <- rr$years[k]
    ints[[z]] <- data.frame(id=bb$PTNUM,group=bb$group,weight_band=bb$weight_band,
                           left=rr$years[k-1],right=et,event=ev)
    if(ev==1) {type <- 'CAV';break}
  }
  eps[[i]] <- data.frame(id=bb$PTNUM,weight_band=bb$weight_band,time=et,event=ev,outcome=type)
}
ii <- do.call(rbind,ints);ep <- do.call(rbind,eps)
stopifnot(nrow(base)==583,nrow(ii)==1477,sum(ii$event)==214)
record('cav_original_cohort',0,nrow(ii))
eta <- c(-log(2),-log(1.5),log(1.5),log(2))
lse <- function(x) {a<-max(x);a+log(sum(exp(x-a)))}
logf <- function(n1,n0,d,x,u) {
  yy <- seq.int(max(0,d-n0),min(d,n1))
  if(length(yy)==1 || u==0) return(0)
  u*x-lse(dhyper(yy,n1,n0,d,log=TRUE)+u*yy)
}
key <- function(d) paste(d$right_bin,d$left_bin,d$weight_band,sep=';')
for(q in c(.1,.25,.5)) {
  x <- ii;x$left_bin <- round(x$left/q);x$right_bin <- round(x$right/q)
  x <- x[x$right_bin>x$left_bin,]
  stopifnot(!anyDuplicated(x[,c('id','right_bin')]))
  group <- split(x,paste(x$right_bin,x$left_bin,x$weight_band,sep=';'))
  cc <- do.call(rbind,lapply(group,function(g) data.frame(right_bin=g$right_bin[1],left_bin=g$left_bin[1],
       weight_band=g$weight_band[1],n=nrow(g),n1=sum(g$group),n0=sum(1-g$group),
       d=sum(g$event),x=sum(g$event*g$group))))
  cc$look_time <- q*(cc$right_bin+.5);cc <- cc[order(cc$look_time,cc$left_bin,cc$weight_band),]
  pc <- read.csv(file.path(root,sprintf('results/cav_original_cells_q%g.csv',q)))
  m <- match(key(cc),key(pc));stopifnot(!anyNA(m),length(m)==nrow(pc))
  record(sprintf('cav_tables_q%g',q),max(abs(as.matrix(cc[,c('n0','n1','d','x')])-as.matrix(pc[m,c('n0','n1','d','x')]))),nrow(cc))
  sold <- setNames(rep(1,length(nn)),names(nn));cc$S <- 1
  for(t in sort(unique(cc$look_time))) {
    jj <- which(cc$look_time==t);cc$S[jj] <- sold[cc$weight_band[jj]]
    for(b in unique(cc$weight_band[jj])) {
      kk <- jj[cc$weight_band[jj]==b]
      sold[b] <- sold[b]*(1-sum(cc$d[kk])/sum(cc$n[kk]))
    }
  }
  record(sprintf('original_S_q%g',q),max(abs(cc$S-pc$old_survival[m])),nrow(cc))
  oldw <- list(LR=rep(1,nrow(cc)),GB=cc$n/as.numeric(nn[cc$weight_band]),PP=cc$S,FH=1-cc$S,GT=1/pmax(cc$S,.12))
  for(w in names(oldw)) {
    logs <- rep(0,4);rr <- list();h <- 0L
    for(t in sort(unique(cc$look_time))) {
      for(j in which(cc$look_time==t)) logs <- logs+vapply(eta*oldw[[w]][j],function(u)logf(cc$n1[j],cc$n0[j],cc$d[j],cc$x[j],u),numeric(1))
      h <- h+1L;rr[[h]] <- data.frame(look_time=t,log_e=lse(logs)-log(4))
    }
    rp <- do.call(rbind,rr);py <- read.csv(file.path(root,sprintf('results/cav_original_paths_q%g.csv',q)))
    py <- py[py$weight==w,];py <- py[order(py$look_time),]
    record(sprintf('original_%s_path_q%g',w,q),max(abs(rp$log_e-py$log_e)),nrow(rp))
  }
  # Independently reconstruct each pre-release endpoint KM risk set in base R.
  for(delay in c(FALSE,TRUE)) {
    ex <- ep;disclosure <- ex$time
    if(delay) {
      dd <- cav[cav$state==4,];death_times<-setNames(dd$years,dd$PTNUM)
      zz <- ex$outcome=='death_before_CAV';disclosure[zz]<-death_times[as.character(ex$id[zz])]
    }
    rb <- round(disclosure/q)
    suffix <- if(delay) 'death_delayed' else 'endpoint_replay'
    hist <- read.csv(file.path(root,sprintf('results/cav_km_history_q%g_%s.csv',q,suffix)))
    err <- 0
    for(j in seq_len(nrow(hist))) {
      known <- ex$weight_band==hist$weight_band[j] & rb<hist$right_bin[j]
      g <- ex[known,];N <- as.numeric(nn[hist$weight_band[j]])
      evtime <- sort(unique(g$time[g$event==1]));ss <- 1
      for(u in evtime) {
        risk <- N-sum(g$time<u);d <- sum(g$time==u & g$event==1)
        ss <- ss*(1-d/risk)
      }
      if(!is.finite(ss) || !is.finite(hist$survival_before[j])) {
        print(list(q=q,delay=delay,row=j,band=hist$weight_band[j],N=N,known=g))
        stop('Nonfinite independent KM')
      }
      err <- max(err,abs(ss-hist$survival_before[j]))
    }
    record(sprintf('prerelease_KM_q%g_%s',q,suffix),err,nrow(hist))
    factors <- read.csv(file.path(root,sprintf('results/cav_revised_factors_q%g_%s.csv',q,suffix)))
    cells <- read.csv(file.path(root,sprintf('results/cav_revised_cells_q%g_%s.csv',q,suffix)))
    cells <- cells[match(factors$update_id,cells$update_id),]
    lv <- mapply(logf,cells$n1,cells$n0,cells$d,cells$x,factors$eta_weight)
    record(sprintf('revised_dhyper_factors_q%g_%s',q,suffix),max(abs(lv-factors$log_factor)),length(lv))
  }
}
write.csv(errors,file.path(output_dir,'independent_R_checks62.csv'),row.names=FALSE)
writeLines(c(capture.output(sessionInfo()),paste('Command:',paste(commandArgs(FALSE),collapse=' '))),file.path(output_dir,'independent_R_session62.txt'))
print(errors,row.names=FALSE)
