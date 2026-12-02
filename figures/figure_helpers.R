# Shared plotting and validation for the manuscript figures. Base R only.
figure_ids <- c('power_comparison_alpha005','power_comparison_alpha0025',
                'null_comparison_alpha005','null_comparison_alpha0025',
                'pilot_power_vs_eta62','cav_evidence62','gs_calibration61','psa_evidence63')
figure_inputs <- c(power_comparison_alpha005='primary_comparison.csv',
 power_comparison_alpha0025='primary_comparison.csv',null_comparison_alpha005='primary_comparison.csv',
 null_comparison_alpha0025='primary_comparison.csv',pilot_power_vs_eta62='pilot_curves.csv',
 cav_evidence62='cav_evidence.csv',gs_calibration61='gs_calibration.csv',psa_evidence63='psa_evidence.csv')
figure_sizes <- list(power_comparison_alpha005=c(498.247,386.980)/72,
 power_comparison_alpha0025=c(498.247,386.980)/72,null_comparison_alpha005=c(498.221,386.980)/72,
 null_comparison_alpha0025=c(498.196,386.980)/72,pilot_power_vs_eta62=c(496.327,381.454)/72,
 cav_evidence62=c(539.739,324.305)/72,gs_calibration61=c(518.4,684)/72,
 psa_evidence63=c(539.748,295.020)/72)
# Figures added for the December 2026 combined manuscript, which includes
# coefficient_operating_characteristics, cav_evidence62 and psa_descriptive_focus.
current_figure_ids <- c('coefficient_operating_characteristics','psa_descriptive_focus')
current_manuscript_figures <- c('coefficient_operating_characteristics','cav_evidence62','psa_descriptive_focus')
figure_inputs <- c(figure_inputs,coefficient_operating_characteristics='coefficient_operating_characteristics.csv',
 psa_descriptive_focus='psa_evidence.csv')
figure_sizes <- c(figure_sizes,list(coefficient_operating_characteristics=c(518.4,403.2)/72,
 psa_descriptive_focus=c(547.2,230.698)/72))
figure_update_requested <- function(args=commandArgs(TRUE)) any(args=='--update-manuscript')
figure_output_arg <- function(figure_dir,args=commandArgs(TRUE)) {
 args<-args[args!='--update-manuscript']
 if(!length(args))return(file.path(figure_dir,'..','build','figures'))
 if(length(args)==2L && args[1]=='--output')return(path.expand(args[2]))
 stop('Usage: Rscript FIGURE.R [--output DIRECTORY] [--update-manuscript]',call.=FALSE)
}
figure_promote <- function(ids,output_dir,figure_dir) {
 files<-file.path(output_dir,paste0(ids,'.pdf'))
 stopifnot(all(file.exists(files)))
 if(!all(file.copy(files,figure_dir,overwrite=TRUE)))stop('Could not replace all manuscript figure PDFs.')
 invisible(files)
}
figure_style <- function() {
 par(family='sans',cex=.86,cex.axis=.91,cex.lab=.98,cex.main=1.02,
     font.main=1,mgp=c(2.45,.62,0),tcl=-.28,las=1,
     col.axis='#262626',col.lab='#161616',fg='#262626',xaxs='r',yaxs='i')
}
figure_grid <- function(y)abline(h=y,col='#E8E8E8',lwd=.65)
figure_series <- function(x,y,se,col,lty,pch,point_cex=.95) {
 stopifnot(length(x)==length(y),length(y)==length(se),all(is.finite(c(x,y,se))),all(se>=0))
 lines(x,y,col=col,lty=lty,lwd=1.35)
 ok<-se>0
 if(any(ok)) {
  segments(x[ok],pmax(0,y[ok]-se[ok]),x[ok],y[ok]+se[ok],col=col,lwd=.75)
  segments(x[ok]/1.018,pmax(0,y[ok]-se[ok]),x[ok]*1.018,pmax(0,y[ok]-se[ok]),col=col,lwd=.75)
  segments(x[ok]/1.018,y[ok]+se[ok],x[ok]*1.018,y[ok]+se[ok],col=col,lwd=.75)
 }
 points(x,y,col=col,pch=pch,cex=point_cex)
}
figure_panel <- function(ylim,title,xlab='',ylab='',bottom=TRUE,right=FALSE,yticks=NULL) {
 plot(c(100,2000),ylim,type='n',log='x',axes=FALSE,xlab=xlab,ylab=ylab,main=title)
 if(is.null(yticks))yticks<-pretty(ylim,5)
 figure_grid(yticks[yticks>=ylim[1]&yticks<=ylim[2]])
 axis(1,at=c(100,200,500,1000,2000),labels=if(bottom)c('100','200','500','1000','2000') else FALSE)
 axis(2,at=yticks,labels=if(right)FALSE else yticks)
 box(bty='l')
}
figure_primary <- function(d,alpha,truth) {
 methods<-c('E_growth','E_power','GS','Fixed');labels<-c('Growth-selected E','Power-selected E','Calibrated GS','Terminal score')
 cols<-c('#2166AC','#B2182B','#1B7837','#6A3D9A');symbols<-c(16,15,17,18)
 use_methods<-if(truth=='Null')seq_len(3L) else seq_len(4L)
 layout(rbind(c(1,2),c(3,4),c(5,5)),heights=c(1,1,.27))
 figure_style();par(mar=c(3.5,4.0,1.65,.6))
 plotted<-0L
 for(sc in c('S1','S2'))for(scheme in c('exact','interval')) {
  x<-d[d$scenario==sc&d$scheme==scheme&d$truth==truth&d$alpha==alpha,]
  yl<-if(truth=='Alternative')c(0,1.02) else c(0,if(alpha==.05).065 else .035)
  title<-paste0(sc,': ',if(scheme=='exact')'exact failures' else 'annual intervals')
  figure_panel(yl,title,if(sc=='S2')'Total sample size' else '',
   if(scheme=='exact')if(truth=='Alternative')'Power' else 'Null crossing probability' else '',
   bottom=sc=='S2',right=scheme=='interval',yticks=if(truth=='Alternative')seq(0,1,.2) else if(alpha==.05)seq(0,.06,.01) else seq(0,.03,.005))
  if(truth=='Null')abline(h=alpha,lty=3,col='#555555',lwd=.8)
  for(j in use_methods) {
   a<-x[x$procedure==methods[j],];a<-a[order(a$n),];stopifnot(nrow(a)==5L,identical(as.integer(a$n),c(100L,200L,500L,1000L,2000L)))
   stopifnot(all(a$probability>=0&a$probability<=1),max(abs(a$probability-a$crossings/a$replicates))<1e-14)
   figure_series(a$n,a$probability,a$mcse,cols[j],j,symbols[j]);plotted<-plotted+nrow(a)
  }
 }
 par(mar=c(0,0,0,0));plot.new()
 legend('center',labels[use_methods],col=cols[use_methods],lty=use_methods,pch=symbols[use_methods],lwd=1.35,
        ncol=2,bty='n',cex=.93,x.intersp=.85,y.intersp=1.05,text.width=max(strwidth(labels[use_methods]))+.035)
 list(plotted_estimates=plotted,errorbars='One Monte Carlo standard error',level=alpha)
}
figure_pilot <- function(d) {
 stopifnot(nrow(d)==400L,all(d$alpha==.05))
 layout(rbind(c(1,2),c(3,4),c(5,5)),heights=c(1,1,.29));figure_style();par(mar=c(3.5,4,1.65,.6))
 markers<-0L;pilot_ylim<-c(0,max(d$crossing_probability)*1.03);pilot_ticks<-pretty(c(0,max(d$crossing_probability)),5)
 for(sc in c('S1','S2'))for(n in c(100L,200L)) {
  z<-d[d$scenario==sc&d$n==n,]
  plot(c(.015,1.25),pilot_ylim,type='n',axes=FALSE,
   xlab=if(sc=='S2')expression(paste('Tilt magnitude ',abs(eta))) else '',
   ylab=if(n==100L)'Pilot crossing probability' else '',main=paste0(sc,': n = ',n))
  figure_grid(pilot_ticks);axis(1,at=seq(0,1.2,.2),labels=if(sc=='S2')seq(0,1.2,.2) else FALSE)
  axis(2,at=pilot_ticks,labels=if(n==100L)pilot_ticks else FALSE);box(bty='l')
  for(i in 1:2) {
   a<-z[z$scheme==c('exact','interval')[i],];a<-a[order(-a$eta),];stopifnot(nrow(a)==50L,!anyDuplicated(a$eta))
   lines(-a$eta,a$crossing_probability,col='#333333',lty=i,lwd=1.2)
   for(j in 1:2) {
    take<-tolower(as.character(a[[c('selected_growth','selected_power')[j]]]))=='true';stopifnot(sum(take)==1L)
    points(-a$eta[take],a$crossing_probability[take],col=c('#2166AC','#B2182B')[j],pch=c(16,0)[j],cex=.82,lwd=1.1)
    markers<-markers+sum(take)
   }
  }
 }
 par(mar=c(0,0,0,0));plot.new()
 legend('center',c('Exact failures','Annual intervals','Growth selection','Power selection'),
  lty=c(1,2,NA,NA),pch=c(NA,NA,16,0),col=c('#333333','#333333','#2166AC','#B2182B'),
  lwd=c(1.2,1.2,NA,NA),ncol=2,bty='n',cex=.93,x.intersp=.75)
 list(plotted_curve_points=400L,selection_markers=markers,level=.05)
}
figure_cav <- function(d) {
 profiles<-c('LR','GB','PP','FH','GT','LR--GT')
 stopifnot(nrow(d)==306L,setequal(unique(d$weight),profiles),all(d$q==.25),all(d$floor==.5),
           all(tolower(as.character(d$delay_death))=='false'),all(is.finite(d$e)),all(d$e>0),!anyDuplicated(d[c('weight','look_time')]))
 cols<-c('#175B80','#C36831','#318578','#9363A4','#B53D4B','#666666')
 # The mixture is the arithmetic average of the complete evidence processes.
 w<-reshape(d[c('weight','look_time','e')],idvar='look_time',timevar='weight',direction='wide')
 stopifnot(max(abs(w[['e.LR--GT']]-(w[['e.LR']]+w[['e.GT']])/2))<1e-10)
 layout(rbind(1,2),heights=c(.13,1));figure_style()
 par(mar=c(0,0,0,0));plot.new()
 legend('center',c('LR','GB','PP','FH','GT','LR-GT'),col=cols,lty=c(1,2,3,4,5,6),lwd=1.65,ncol=6,bty='n',cex=.95,x.intersp=.65)
 par(mar=c(3.7,4.5,.15,.6))
 plot(c(0,18.5),c(.1,1000),type='n',log='y',axes=FALSE,
  xlab='Aligned follow-up since transplantation (years)',ylab='Descriptive accumulated evidence')
 figure_grid(c(.1,1,10,100,1000));axis(1,at=seq(0,18,3));axis(2,at=c(.1,1,10,100,1000),labels=c('0.1','1','10','100','1000'));box(bty='l')
 for(i in seq_along(profiles)) {
  z<-d[d$weight==profiles[i],];z<-z[order(z$look_time),];stopifnot(nrow(z)==51L,all(diff(z$look_time)>0))
  lines(c(0,z$look_time),c(1,z$e),type='s',col=cols[i],lty=i,lwd=1.55)
 }
 abline(h=20,lty=2,col='#333333',lwd=.9);text(18.2,26,'Reference 20',adj=c(1,0),cex=.86)
 list(plotted_path_points=306L,profiles=6L,reference=20,initial_wealth=1)
}
figure_psa <- function(d) {
 profiles<-c('LR','GB','PP','FH','GT','LR--GT')
 stopifnot(nrow(d)==24L,setequal(unique(d$weight),profiles),all(d$q==6),
           all(is.finite(d$e)),all(d$e>0),!anyDuplicated(d[c('weight','look_time')]),
           max(abs(log(d$e)-d$log_e))<1e-12)
 # Preserve the arithmetic mixture of complete evidence paths.
 w<-reshape(d[c('weight','look_time','e')],idvar='look_time',timevar='weight',direction='wide')
 stopifnot(max(abs(w[['e.LR--GT']]-(w[['e.LR']]+w[['e.GT']])/2))<1e-10)
 cols<-c('#175B80','#C36831','#318578','#9363A4','#B53D4B','#666666')
 layout(rbind(1,2),heights=c(.13,1));figure_style()
 par(mar=c(0,0,0,0));plot.new()
 legend('center',c('LR','GB','PP','FH','GT','LR-GT'),col=cols,lty=c(1,2,3,4,5,6),lwd=1.65,ncol=6,bty='n',cex=.95,x.intersp=.65)
 par(mar=c(3.7,4.5,.15,.6))
 plot(c(0,24.5),c(.4,35),type='n',log='y',axes=FALSE,
  xlab='Aligned follow-up (stored time units)',ylab='Descriptive accumulated evidence')
 ticks<-c(.5,1,2,5,10,20);figure_grid(ticks)
 axis(1,at=c(0,6,12,18,24));axis(2,at=ticks,labels=c('0.5','1','2','5','10','20'));box(bty='l')
 for(i in seq_along(profiles)) {
  z<-d[d$weight==profiles[i],];z<-z[order(z$look_time),]
  stopifnot(identical(as.numeric(z$look_time),c(6,12,18,24)))
  lines(c(0,z$look_time),c(1,z$e),type='s',col=cols[i],lty=i,lwd=1.55)
 }
 abline(h=20,lty=2,col='#333333',lwd=.9);text(24,23,'Reference 20',adj=c(1,0),cex=.86)
 list(plotted_path_points=24L,profiles=6L,reference=20,initial_wealth=1,
      time_units='stored time units; no physical conversion')
}
figure_gs <- function(d) {
 pm<-c('E_all','E_annual','GS_calibrated','OBF_1.96','Fixed')
 stopifnot(nrow(d)==100L,setequal(unique(d$procedure),pm),all(d$truth=='Alternative'))
 cols<-c('#116B97','#39A5C5','#DF6726','#8A8A8A','#333333');lt<-c(1,2,1,4,3);pch<-c(16,0,17,18,4)
 layout(rbind(c(1,1),c(2,3),c(4,5),c(6,7),c(8,9),c(10,10)),heights=c(.43,1,1,1,1,.30))
 figure_style();par(mar=c(0,0,0,0));plot.new()
 legend('center',c('E: every release','E: annual looks','Calibrated GS','OBF(1.96)','Fixed endpoint'),
  col=cols,lty=lt,pch=pch,lwd=1.25,ncol=3,bty='n',cex=.94,x.intersp=.7,y.intersp=1.05)
 plotted<-0L
 for(sc in c('S1','S2'))for(metric in c('rejection_probability','mean_capped_stop'))for(scheme in c('interval','exact')) {
  cap<-if(sc=='S1')8 else 10;bottom<-sc=='S2'&&metric=='mean_capped_stop'
  par(mar=c(if(bottom)3.25 else 1.5,4.6,if(sc=='S1'&&metric=='rejection_probability')1.7 else .45,.65))
  power<-metric=='rejection_probability';yl<-if(power)c(0,1.03) else c(0,cap*1.035)
  label<-if(scheme=='interval')paste0(if(sc=='S1')'Timing effect' else 'Cure difference','\n',if(power)'Power by planned end' else 'Mean capped duration (years)') else ''
  title<-if(sc=='S1'&&power)if(scheme=='interval')'Interval observations' else 'Exact observations' else ''
  figure_panel(yl,title,if(bottom)'Total sample size' else '',label,bottom=bottom,right=scheme=='exact',yticks=if(power)seq(0,1,.2) else seq(0,cap,2))
  z<-d[d$scenario==sc&d$scheme==scheme,]
  for(j in seq_along(pm)) {
   a<-z[z$procedure==pm[j],];a<-a[order(a$n),];stopifnot(nrow(a)==5L,identical(as.integer(a$n),c(100L,200L,500L,1000L,2000L)))
   se<-a[[if(power)'mcse' else 'mean_capped_stop_mcse']]
   figure_series(a$n,a[[metric]],se,cols[j],lt[j],pch[j],point_cex=.80);plotted<-plotted+nrow(a)
  }
 }
 par(mar=c(0,0,0,0));plot.new()
 text(.5,.62,'5,000 alternative datasets per design; bars show one Monte Carlo SE.',cex=.82)
 text(.5,.17,'The two E curves coincide for annual interval observations.',cex=.82)
 list(plotted_estimates=plotted,errorbars='One Monte Carlo standard error',level=.05)
}
figure_coefficient <- function(d) {
 # Power and mean capped duration of the Growth (E_growth) and Deadline (E_power)
 # coefficients under exact and annual (interval) observation, level 0.05.
 stopifnot(nrow(d)==40L,all(d$truth=='Alternative'),all(d$alpha==.05),
           setequal(unique(d$procedure),c('E_growth','E_power')),setequal(unique(d$scheme),c('exact','interval')),
           all(d$probability>=0&d$probability<=1),max(abs(d$probability-d$crossings/d$replicates))<1e-12,
           all(is.finite(d$mean_capped_stop)),all(d$mean_capped_stop>0))
 series<-data.frame(scheme=c('exact','exact','interval','interval'),procedure=c('E_growth','E_power','E_growth','E_power'),
  label=c('Exact / Growth','Exact / Deadline','Annual / Growth','Annual / Deadline'),
  col=c('#2A5F85','#2A5F85','#B35C26','#B35C26'),lty=c(1,2,1,2),pch=c(16,15,17,18),cex=c(.95,.95,.95,1.2),stringsAsFactors=FALSE)
 layout(rbind(c(1,2),c(3,4),c(5,5)),heights=c(1,1,.24));figure_style()
 plotted<-0L
 for(metric in c('probability','mean_capped_stop'))for(sc in c('S1','S2')) {
  power<-metric=='probability';z<-d[d$scenario==sc,]
  if(power) {ylim<-c(0,1.03);ticks<-seq(0,1,.2);labels<-formatC(ticks,format='f',digits=1)} else {
   cap<-if(sc=='S1')8 else 10;pad<-.04*diff(range(z[[metric]]))
   ylim<-c(min(z[[metric]])-pad,max(cap,max(z[[metric]])+pad)+.05);ticks<-seq(2,cap,2);labels<-ticks}
  par(mar=c(if(power)1.9 else 3.6,4.3,if(power)1.8 else .7,.6))
  plot(c(100,2000),ylim,type='n',log='x',axes=FALSE,xlab=if(power)'' else 'Sample size',
       ylab=if(sc=='S1')if(power)'Power' else 'Mean capped duration (years)' else '',main=if(power)sc else '')
  figure_grid(ticks);axis(1,at=c(100,200,500,1000,2000),labels=if(power)FALSE else c('100','200','500','1000','2000'))
  axis(2,at=ticks,labels=labels);box(bty='l')
  for(j in seq_len(nrow(series))) {
   a<-z[z$scheme==series$scheme[j]&z$procedure==series$procedure[j],];a<-a[order(a$n),]
   stopifnot(nrow(a)==5L,identical(as.integer(a$n),c(100L,200L,500L,1000L,2000L)))
   lines(a$n,a[[metric]],col=series$col[j],lty=series$lty[j],lwd=1.45)
   points(a$n,a[[metric]],col=series$col[j],pch=series$pch[j],cex=series$cex[j]);plotted<-plotted+nrow(a)
  }
 }
 par(mar=c(0,0,0,0));plot.new()
 legend('center',series$label,col=series$col,lty=series$lty,pch=series$pch,pt.cex=series$cex,lwd=1.45,
        ncol=2,bty='n',cex=.95,x.intersp=.85,y.intersp=1.1,text.width=max(strwidth(series$label))+.06)
 list(plotted_estimates=plotted,level=.05,errorbars='none')
}
figure_psa_focus <- function(d) {
 # Same q=6 PsA evidence paths as psa_evidence63, drawn without a reference line.
 profiles<-c('LR','GB','PP','FH','GT','LR--GT')
 stopifnot(nrow(d)==24L,setequal(unique(d$weight),profiles),all(d$q==6),
           all(is.finite(d$e)),all(d$e>0),!anyDuplicated(d[c('weight','look_time')]),
           max(abs(log(d$e)-d$log_e))<1e-12)
 w<-reshape(d[c('weight','look_time','e')],idvar='look_time',timevar='weight',direction='wide')
 stopifnot(max(abs(w[['e.LR--GT']]-(w[['e.LR']]+w[['e.GT']])/2))<1e-10)
 cols<-c('#175B80','#C36831','#318578','#9363A4','#B53D4B','#666666')
 layout(rbind(1,2),heights=c(.15,1));figure_style()
 par(mar=c(0,0,0,0));plot.new()
 # The en dash needs a UTF-8 session; fall back to a hyphen otherwise.
 mixture<-if(isTRUE(l10n_info()[['UTF-8']]))'LR\u2013GT' else 'LR-GT'
 legend('center',c('LR','GB','PP','FH','GT',mixture),col=cols,lty=1,lwd=1.8,ncol=6,bty='n',cex=.95,x.intersp=.6,seg.len=1.6)
 par(mar=c(3.5,4.5,.15,.8))
 plot(c(0,24.6),c(.48,14),type='n',log='y',axes=FALSE,xaxs='i',
  xlab='Follow-up (stored time units)',ylab='Likelihood-ratio path')
 ticks<-c(.5,1,2,5,10);figure_grid(ticks)
 axis(1,at=c(0,6,12,18,24));axis(2,at=ticks,labels=c('0.5','1','2','5','10'));box(bty='l')
 for(i in seq_along(profiles)) {
  z<-d[d$weight==profiles[i],];z<-z[order(z$look_time),]
  stopifnot(identical(as.numeric(z$look_time),c(6,12,18,24)))
  lines(c(0,z$look_time),c(1,z$e),type='s',col=cols[i],lty=1,lwd=1.8)
 }
 list(plotted_path_points=24L,profiles=6L,reference='none',initial_wealth=1,
      time_units='stored time units; no physical conversion')
}
render_current_figure <- function(id,figure_dir,output_dir) {
 stopifnot(id%in%c(figure_ids,current_figure_ids))
 figure_dir<-normalizePath(figure_dir,mustWork=TRUE)
 dir.create(output_dir,recursive=TRUE,showWarnings=FALSE);output_dir<-normalizePath(output_dir,mustWork=TRUE)
 input<-file.path(figure_dir,'data',figure_inputs[[id]]);d<-read.csv(input,stringsAsFactors=FALSE,check.names=FALSE)
 output<-file.path(output_dir,paste0(id,'.pdf'));size<-round(figure_sizes[[id]]*72)/72
 pdf(output,width=size[1]+1e-7,height=size[2]+1e-7,pointsize=10,family='Helvetica',useDingbats=FALSE,onefile=FALSE,compress=TRUE,
     encoding=if(id%in%current_figure_ids)'WinAnsi.enc' else 'default')
 on.exit(dev.off(),add=TRUE)
 result<-if(startsWith(id,'power_comparison')||startsWith(id,'null_comparison'))
  figure_primary(d,if(endsWith(id,'005')).05 else .025,if(startsWith(id,'power'))'Alternative' else 'Null') else
  switch(id,pilot_power_vs_eta62=figure_pilot(d),cav_evidence62=figure_cav(d),gs_calibration61=figure_gs(d),psa_evidence63=figure_psa(d),
         coefficient_operating_characteristics=figure_coefficient(d),psa_descriptive_focus=figure_psa_focus(d))
 dev.off();on.exit(NULL,add=FALSE)
 inventory<-data.frame(figure=id,source_R=paste0(id,'.R'),helper_R='figure_helpers.R',
  data_CSV=paste0('data/',figure_inputs[[id]]),PDF=paste0(id,'.pdf'),width_inches=size[1],height_inches=size[2],
  source_MD5=unname(tools::md5sum(file.path(figure_dir,paste0(id,'.R')))),helper_MD5=unname(tools::md5sum(file.path(figure_dir,'figure_helpers.R'))),
  data_MD5=unname(tools::md5sum(input)),PDF_MD5=unname(tools::md5sum(output)),R=R.version.string,
  data_rows=nrow(d),plotted_values=if(!is.null(result$plotted_estimates))result$plotted_estimates else if(!is.null(result$plotted_curve_points))result$plotted_curve_points else result$plotted_path_points)
 write.csv(inventory,file.path(output_dir,paste0(id,'_inventory.csv')),row.names=FALSE)
 invisible(inventory)
}
