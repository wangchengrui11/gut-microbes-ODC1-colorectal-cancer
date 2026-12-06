# CIBERSORT reviewer revision: GSE142279 + GSE74602
# Save in the folder containing merge.normalize.txt and CIBERSORT-Results.txt.
# R >= 4.2; base R only. Run source('CIBERSORT_revision.R', encoding='UTF-8').
options(stringsAsFactors=FALSE, timeout=max(300,getOption('timeout')))
set.seed(20261202)
# -------------------------- USER SETTINGS --------------------------
# setwd('F:/your/path')  # or use RStudio Session > Set Working Directory
expr_file <- 'merge.normalize.txt'
old_file <- 'CIBERSORT-Results.txt' # original filtered results, keep unchanged
full_file <- 'CIBERSORT-Results-all.txt' # unfiltered, including P-value
pair_file <- 'patient_pairs_verified.tsv' # optional verified sample / patient_id table
clinical_file <- 'clinical_metadata.tsv' # optional sample + age/sex/stage/... columns
out <- 'CIBERSORT_revision_results'
# If no full_file: optional new deconvolution, per cohort on verified linear input.
# Not automatic: first confirm scale, signature, preprocessing and original settings.
run_deconvolution <- FALSE
linear_files <- c(GSE142279='GSE142279.linear.txt', GSE74602='GSE74602.linear.txt')
qn <- c(GSE142279=FALSE, GSE74602=TRUE) # confirm for actual platforms/preprocessing
permutations <- 1000L
n_boot <- 1000L
n_perm <- 4999L
zero_deltas <- c(1e-6,1e-5,1e-4)
# ------------------- AUTOMATIC INPUT DIRECTORY --------------------
# First try the current working directory and the script directory.
# If neither contains both required files, select the expression file manually.
script_path <- tryCatch(sys.frame(1)$ofile, error=function(e) NULL)
if (is.null(script_path)) {
  arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
  if (length(arg)) script_path <- sub("^--file=", "", arg[1])
}
script_dir <- if (length(script_path) && file.exists(script_path[1])) {
  dirname(normalizePath(script_path[1], winslash='/'))
} else {
  getwd()
}
helper_script <- file.path(script_dir, 'CIBERSORT.R')
roots <- getwd()
if (length(script_path) && file.exists(script_path[1])) {
  roots <- unique(c(roots, dirname(normalizePath(script_path[1], winslash="/", mustWork=TRUE))))
}
# Include immediate subfolders, e.g. a freshly extracted ZIP folder.
candidates <- unique(c(roots, unlist(lapply(roots, function(d) list.dirs(d, full.names=TRUE, recursive=FALSE)))))
valid_dir <- candidates[vapply(candidates, function(d) all(file.exists(file.path(d, c(expr_file, old_file)))), logical(1))]
if (length(valid_dir)) {
  setwd(valid_dir[1])
} else {
  if (!interactive()) stop("Input files not found. Set working directory to the extracted data folder before running. Current directory: ", getwd())
  message("Please select merge.normalize.txt in the file dialog.")
  selected_expr <- normalizePath(file.choose(), winslash="/", mustWork=TRUE)
  setwd(dirname(selected_expr))
  expr_file <- selected_expr
  if (!file.exists(old_file)) {
    message("Please select CIBERSORT-Results.txt in the file dialog.")
    old_file <- normalizePath(file.choose(), winslash="/", mustWork=TRUE)
  }
}
message("Data directory: ", getwd())
message("Expression matrix: ", normalizePath(expr_file, winslash="/", mustWork=FALSE))
message("Filtered CIBERSORT result: ", normalizePath(old_file, winslash="/", mustWork=FALSE))
if (!file.exists(expr_file) || !file.exists(old_file)) stop("Required input files not found: ", getwd())
if (!file.exists(full_file)) message("Unfiltered CIBERSORT results not found; complete-case and threshold sensitivity analyses remain limited to available information.")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
write_tsv <- function(x,name) write.table(x,file.path(out,name),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
read_tsv <- function(f) read.delim(f,check.names=FALSE,stringsAsFactors=FALSE,quote='',comment.char='',fileEncoding='UTF-8-BOM')
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
gsm <- function(x) {x <- toupper(trimws(x)); ifelse(grepl('GSM[0-9]+',x),sub('.*?(GSM[0-9]+).*','\\1',x,perl=TRUE),NA_character_)}

e <- read_tsv(expr_file)
if(anyDuplicated(e[[1]])) stop('Duplicated gene identifiers in expression file; resolve before running.')
X <- as.matrix(e[,-1,drop=FALSE]); storage.mode(X)<-'double'; rownames(X)<-e[[1]]
meta <- data.frame(sample=colnames(X),gsm=gsm(colnames(X)),cohort=sub('_.*','',colnames(X)),group=ifelse(grepl('_Control$',colnames(X),ignore.case=TRUE),'Normal',ifelse(grepl('_Treat$',colnames(X),ignore.case=TRUE),'Tumor',NA)))
if(anyNA(meta$gsm)||anyNA(meta$group)||anyDuplicated(meta$gsm)||any(!meta$cohort %in% names(linear_files))) stop('Unexpected expression sample IDs; inspect metadata.')
meta$group <- factor(meta$group,levels=c('Normal','Tumor'))
cell <- c('B cells naive','B cells memory','Plasma cells','T cells CD8','T cells CD4 naive','T cells CD4 memory resting','T cells CD4 memory activated','T cells follicular helper','T cells regulatory (Tregs)','T cells gamma delta','NK cells resting','NK cells activated','Monocytes','Macrophages M0','Macrophages M1','Macrophages M2','Dendritic cells resting','Dendritic cells activated','Mast cells resting','Mast cells activated','Eosinophils','Neutrophils')
canon <- function(s) tolower(gsub('[^a-zA-Z0-9]','',s))
read_ciber <- function(f){
  d<-read_tsv(f); ids<-gsm(d[[1]]); if(anyNA(ids)||anyDuplicated(ids)) stop('Invalid or duplicated GSM IDs in ',f)
  idx<-match(canon(cell),canon(names(d))); if(anyNA(idx)) stop('Missing LM22 cell columns in ',f,': ',paste(cell[is.na(idx)],collapse=', '))
  M<-as.matrix(data.frame(lapply(d[idx],num),check.names=FALSE)); colnames(M)<-cell; rownames(M)<-ids
  i<-match(ids,meta$gsm); if(anyNA(i)) stop('Unmatched samples in ',f)
  pidx<-match('pvalue',canon(names(d))); if(is.na(pidx)) pidx<-match('pval',canon(names(d)))
  p<-if(is.na(pidx)) rep(NA_real_,nrow(M)) else num(d[[pidx]])
  if(any(is.finite(p)&(p<0|p>1))) stop('Invalid deconvolution P values in ',f)
  qidx<-match(c('correlation','rmse'),canon(names(d)))
  valid<-apply(M,1,function(v) all(is.finite(v))&&all(v>=0)&&abs(sum(v)-1)<0.01)
  list(M=M,valid=valid,p=p,has_p=!is.na(pidx),correlation=if(is.na(qidx[1])) rep(NA_real_,length(ids)) else num(d[[qidx[1]]]),rmse=if(is.na(qidx[2])) rep(NA_real_,length(ids)) else num(d[[qidx[2]]]))
}
old<-read_ciber(old_file)
meta$original_retained<-meta$gsm %in% rownames(old$M)[old$valid]
meta$original_status<-ifelse(meta$original_retained,'Present in filtered file','Absent from filtered file; reason not individually verified')
# --------------------------- PAIR MAPPING --------------------------
# Download GEO series matrix headers only for source patient titles, not to infer from row order.
get_geo_titles<-function(gse){
  f<-file.path(out,paste0(gse,'_series_matrix.txt.gz'))
  if(!file.exists(f)){
    url<-sprintf('https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/matrix/%s_series_matrix.txt.gz',substr(gse,1,nchar(gse)-3),gse,gse)
    status<-tryCatch(download.file(url,f,mode='wb',quiet=TRUE),error=function(e) 1L)
    if(!identical(as.integer(status),0L)){unlink(f);stop('GEO download failed: ',gse)}
  }
  con<-gzfile(f,'rt');on.exit(close(con)); title<-id<-NULL
  repeat {line<-readLines(con,n=1,warn=FALSE);if(!length(line)||startsWith(line,'!series_matrix_table_begin')) break
    if(startsWith(line,'!Sample_title\t')) title<-strsplit(line,'\t',fixed=TRUE)[[1]][-1]
    if(startsWith(line,'!Sample_geo_accession\t')) id<-strsplit(line,'\t',fixed=TRUE)[[1]][-1]
    if(!is.null(title)&&!is.null(id)) break
  }
  strip<-function(z) gsub('^"|"$','',z)
  if(is.null(title)||is.null(id)||length(title)!=length(id)) stop('Cannot read GEO titles: ',gse)
  data.frame(gsm=strip(id),title=strip(title))
}
meta$patient_id<-NA_character_;meta$geo_title<-NA_character_
if(file.exists(pair_file)){
  pp<-read_tsv(pair_file);stopifnot(all(c('sample','patient_id')%in%names(pp)))
  if(anyDuplicated(gsm(pp$sample))) stop('Duplicated patient map sample IDs')
  ix<-match(meta$gsm,gsm(pp$sample)); meta$patient_id<-ifelse(is.na(ix)|is.na(pp$patient_id[ix])|!nzchar(trimws(pp$patient_id[ix])),NA_character_,paste(meta$cohort,pp$patient_id[ix],sep=':'))
}else{
  for(co in unique(meta$cohort)){
    ix<-which(meta$cohort==co)
    gg<-tryCatch(get_geo_titles(co),error=function(e){warning(conditionMessage(e));NULL})
    if(is.null(gg)) next
    tt<-gg$title[match(meta$gsm[ix],gg$gsm)];meta$geo_title[ix]<-tt
    pat<-if(co=='GSE142279') '_[NT]$' else '_[AB]$'
    ok<-!is.na(tt)&grepl(pat,tt,ignore.case=TRUE)
    if(co=='GSE142279') ok<-ok & ifelse(meta$group[ix]=='Normal',grepl('_N$',tt,ignore.case=TRUE),grepl('_T$',tt,ignore.case=TRUE))
    meta$patient_id[ix[ok]]<-paste(co,sub(pat,'',tt[ok],ignore.case=TRUE),sep=':')
  }
}
# No guessed pairs. A/B titles identify patients; original group labels must still be checked against GEO.
for(p in unique(na.omit(meta$patient_id))){ii<-which(meta$patient_id==p);if(length(ii)!=2L||!setequal(as.character(meta$group[ii]),c('Normal','Tumor'))) {warning('Unresolved pair: ',p);meta$patient_id[ii]<-NA}}
write_tsv(meta[,c('sample','gsm','cohort','group','geo_title','patient_id')],'01_patient_pair_audit.tsv')
if(anyNA(meta$patient_id)) warning('Some patient IDs unresolved. Supply verified sample/patient_id table; paired analyses use only verified complete pairs.')
# ----------------------- OPTIONAL DECONVOLUTION --------------------
if(run_deconvolution){
  if(file.exists(full_file)) stop('Full result already exists; do not overwrite. Set run_deconvolution=FALSE.')
  if(!all(file.exists(c(helper_script,'LM22.txt',linear_files)))) stop('Provide CIBERSORT.R, LM22.txt and verified per-cohort linear matrices.')
  source(helper_script)
  res<-list()
  for(co in names(linear_files)){
    d<-read_tsv(linear_files[[co]]);v<-as.matrix(d[,-1,drop=FALSE]);storage.mode(v)<-'double'
    if(any(!is.finite(v))||any(v<0)||anyDuplicated(d[[1]])) stop('Invalid linear matrix for ',co)
    if(!setequal(gsm(colnames(v)),meta$gsm[meta$cohort==co])) stop('Sample mismatch in ',co)
    if(max(v)<50) warning('Check that ',co,' is genuinely linear; some CIBERSORT.R versions automatically exponentiate low-range inputs.')
    set.seed(20261202); r<-CIBERSORT('LM22.txt',linear_files[[co]],perm=permutations,QN=unname(qn[co]));res[[co]]<-data.frame(id=rownames(r),r,check.names=FALSE)
  }
  write.table(do.call(rbind,res),full_file,sep='\t',quote=FALSE,row.names=FALSE)
}
full<-if(file.exists(full_file)) read_ciber(full_file) else NULL
if(!is.null(full)){
  m<-match(meta$gsm,rownames(full$M));meta$full_available<-!is.na(m)&full$valid[m];meta$full_p<-full$p[m];meta$full_correlation<-full$correlation[m];meta$full_rmse<-full$rmse[m]
  meta$full_status<-ifelse(is.na(m),'No returned estimate',ifelse(!meta$full_available,'Invalid fraction estimate',ifelse(is.na(meta$full_p),'Valid fractions; missing P-value',ifelse(meta$full_p<.05,'P < 0.05','P >= 0.05'))))
  if(any(!meta$full_available)) warning('Full results do not include valid estimates for all 100 samples; use available-sample wording.')
  if(!full$has_p) warning('Full file lacks deconvolution P-value; threshold analyses cannot run.')
}else{meta$full_available<-NA;meta$full_p<-NA_real_;meta$full_status<-'Full unfiltered output not supplied'}
write_tsv(meta,'02_sample_audit.tsv')
count_rows<-function(d,label){data.frame(scope=label,group=levels(meta$group),total=as.integer(table(factor(d$group,levels=levels(meta$group)))),retained=sapply(levels(meta$group),function(g)sum(d$group==g&d$original_retained)),excluded=sapply(levels(meta$group),function(g)sum(d$group==g&!d$original_retained)),row.names=NULL)}
counts<-do.call(rbind,c(list(count_rows(meta,'Overall')),lapply(split(meta,meta$cohort),function(d)count_rows(d,as.character(d$cohort[1])))))
counts$excluded_fraction<-counts$excluded/counts$total;write_tsv(counts,'03_original_exclusion_counts.tsv')
# ---------------------- INCLUSION CHARACTERISTICS -----------------
# Descriptive SMD by tissue (overall and by cohort). PCA only describes expression, not clinical covariates.
keep<-apply(X,1,function(x)all(is.finite(x))&&sd(x)>0)
pc<-prcomp(t(X[keep,,drop=FALSE]),center=TRUE,scale.=FALSE,rank.=2)$x
features<-data.frame(sample=meta$sample,PC1=pc[meta$sample,1],PC2=pc[meta$sample,2]);for(g in intersect(c('MMP7','ODC1','SAE1'),rownames(X))) features[[g]]<-X[g,meta$sample]
if(file.exists(clinical_file)){
  cl<-read_tsv(clinical_file);if(!'sample'%in%names(cl)||anyDuplicated(gsm(cl$sample))) stop('Invalid clinical metadata')
  for(v in setdiff(names(cl),'sample')) if(!v%in%names(features)) features[[v]]<-cl[[v]][match(meta$gsm,gsm(cl$sample))]
}
write_tsv(cbind(meta,features[,-1,drop=FALSE]),'04_sample_characteristics.tsv')
smd<-function(a,b){a<-a[is.finite(a)];b<-b[is.finite(b)];if(length(a)<2||length(b)<2)return(NA_real_);s<-sqrt((var(a)+var(b))/2);if(s==0)return(if(mean(a)==mean(b))0 else NA_real_);(mean(a)-mean(b))/s}
char_rows<-list(); k<-0L
for(co in c('Overall',unique(meta$cohort)))for(gr in levels(meta$group)){
  ix<-which(meta$group==gr & (co=='Overall'|meta$cohort==co));a<-ix[meta$original_retained[ix]];b<-ix[!meta$original_retained[ix]]
  for(v in setdiff(names(features),'sample')){
    x<-features[[v]]
    if(is.numeric(x)){
      aa<-x[a];bb<-x[b];aa<-aa[is.finite(aa)];bb<-bb[is.finite(bb)];k<-k+1L
      char_rows[[k]]<-data.frame(cohort=co,group=gr,feature=v,retained_n=length(aa),excluded_n=length(bb),retained_value=if(length(aa))mean(aa) else NA,excluded_value=if(length(bb))mean(bb) else NA,SMD=smd(aa,bb))
    }else for(lv in unique(na.omit(x))){
      aa<-as.numeric(x[a]==lv);bb<-as.numeric(x[b]==lv);k<-k+1L;char_rows[[k]]<-data.frame(cohort=co,group=gr,feature=paste(v,lv,sep='='),retained_n=sum(!is.na(aa)),excluded_n=sum(!is.na(bb)),retained_value=mean(aa,na.rm=TRUE),excluded_value=mean(bb,na.rm=TRUE),SMD=smd(aa,bb))
    }
  }
}
write_tsv(do.call(rbind,char_rows),'05_included_vs_excluded_SMD.tsv')
pdf(file.path(out,'Sample_selection_PCA.pdf'),width=8,height=4);par(mfrow=c(1,2),mar=c(4,4,3,1));for(gr in levels(meta$group)){i<-which(meta$group==gr);plot(features$PC1[i],features$PC2[i],pch=ifelse(meta$original_retained[i],19,1),col=ifelse(meta$cohort[i]=='GSE142279','#3275A8','#C16B42'),xlab='PC1',ylab='PC2',main=gr);legend('topright',c('Retained','Not retained'),pch=c(19,1),bty='n',cex=.8)};dev.off()
# -------------------- ANALYSIS SETS / PAIRED TESTS ------------------
sets<-list(original_retained=list(M=old$M[old$valid,,drop=FALSE],source='Original filtered output'))
if(!is.null(full)){
  sets$all_valid<-list(M=full$M[full$valid,,drop=FALSE],source='Full deconvolution output')
  if(full$has_p){for(t in c(.05,.10)){ok<-full$valid & is.finite(full$p)&full$p<t;sets[[if(t==.05)'P_lt_0.05' else 'P_lt_0.10']]<-list(M=full$M[ok,,drop=FALSE],source='Full deconvolution output')}}
}
get_pairs<-function(M,co='Overall'){
  d<-meta[match(rownames(M),meta$gsm),,drop=FALSE]; d<-d[!is.na(d$patient_id)&(co=='Overall'|d$cohort==co),,drop=FALSE]
  a<-d[d$group=='Normal',];b<-d[d$group=='Tumor',];p<-intersect(a$patient_id,b$patient_id)
  list(normal=M[a$gsm[match(p,a$patient_id)],,drop=FALSE],tumor=M[b$gsm[match(p,b$patient_id)],,drop=FALSE],id=p)
}
clr<-function(M,delta){if(!nrow(M))return(M);M<-M/rowSums(M);for(i in seq_len(nrow(M))){z<-M[i,]==0;M[i,!z]<-M[i,!z]*(1-sum(z)*delta);M[i,z]<-delta};L<-log(M);L-rowMeans(L)}
paired_p<-function(d){if(length(d)<3)return(NA_real_);if(all(d==0))return(1);tryCatch(wilcox.test(d,mu=0,exact=FALSE,correct=TRUE)$p.value,error=function(e) NA_real_)}
paired_stats<-function(M,scope,analysis,scale){
  pr<-get_pairs(M,scope);n<-length(pr$id);if(n<3)return(NULL)
  D<-pr$tumor-pr$normal
  # patient-level bootstrap percentile intervals for median paired difference; not simultaneous CIs.
  inds<-replicate(n_boot,sample.int(n,n,replace=TRUE),simplify=FALSE)
  ans<-lapply(seq_along(cell),function(j){d<-D[,j];ci<-quantile(vapply(inds,function(i) median(d[i]),numeric(1)),c(.025,.975),names=FALSE);data.frame(analysis=analysis,cohort=scope,scale=scale,cell=cell[j],n_pairs=n,median_normal=median(pr$normal[,j]),median_tumor=median(pr$tumor[,j]),median_paired_difference=median(d),CI_low=ci[1],CI_high=ci[2],paired_P=paired_p(d))})
  ans<-do.call(rbind,ans);ans$BH_FDR<-p.adjust(ans$paired_P,'BH',n=22);ans
}
# Global paired compositional test: sign-flip permutation of the CLR pair differences.
# Tests paired mean CLR shift under exchangeability of within-pair tissue labels.
global_test<-function(M,analysis,delta,scope='Overall'){
  p<-get_pairs(clr(M,delta),scope);D<-p$tumor-p$normal;n<-nrow(D);if(n<3)return(NULL)
  obs<-sum(colMeans(D)^2);null<-replicate(n_perm,sum(colMeans(D*sample(c(-1,1),n,replace=TRUE))^2));data.frame(analysis=analysis,cohort=scope,delta=delta,n_pairs=n,statistic=obs,P=(1+sum(null>=obs))/(n_perm+1))
}
all_stats<-list(); global<-list(); availability<-list(); ii<-0; jj<-0; kk<-0
for(nm in names(sets)){
  M<-sets[[nm]]$M;d<-meta[match(rownames(M),meta$gsm),,drop=FALSE]
  for(co in c('Overall',unique(meta$cohort))){
    p<-get_pairs(M,co);z<-d[co=='Overall'|d$cohort==co,,drop=FALSE];kk<-kk+1
    availability[[kk]]<-data.frame(analysis=nm,source=sets[[nm]]$source,cohort=co,n_normal=sum(z$group=='Normal'),n_tumor=sum(z$group=='Tumor'),n_complete_pairs=length(p$id))
    ii<-ii+1;all_stats[ii]<-list(paired_stats(M,co,nm,'Fraction'))
    for(delta in zero_deltas){ii<-ii+1;all_stats[ii]<-list(paired_stats(clr(M,delta),co,nm,paste0('CLR_',format(delta,scientific=TRUE))));jj<-jj+1;global[jj]<-list(global_test(M,nm,delta,co))}
  }
}
# list indexing with NULL may shorten lists; Filter removes unavailable analyses.
av<-do.call(rbind,availability);write_tsv(av,'06_analysis_sample_counts.tsv')
ss<-Filter(Negate(is.null),all_stats);stats<-if(length(ss))do.call(rbind,ss) else NULL
if(!is.null(stats))write_tsv(stats,'07_paired_22cells_P_FDR_effects.tsv')
gg<-Filter(Negate(is.null),global);if(length(gg))write_tsv(do.call(rbind,gg),'08_global_CLR_permutation.tsv')
# Supplementary exploratory unpaired analysis of original retained samples only; not primary.
M<-sets$original_retained$M;g<-meta$group[match(rownames(M),meta$gsm)];un<-data.frame(cell=cell,normal_median=apply(M[g=='Normal',,drop=FALSE],2,median),tumor_median=apply(M[g=='Tumor',,drop=FALSE],2,median),P=sapply(seq_along(cell),function(j) if(length(unique(M[,j]))<2)1 else wilcox.test(M[g=='Normal',j],M[g=='Tumor',j],exact=FALSE)$p.value));un$BH_FDR<-p.adjust(un$P,'BH',n=22);write_tsv(un,'09_original_unpaired_descriptive_only.tsv')
# ----------------------------- FIGURES -----------------------------
# Figure 2C-E: main available analysis; use full estimates only if supplied.
main<-if('all_valid'%in%names(sets))'all_valid' else 'original_retained';M<-sets[[main]]$M;pr<-get_pairs(M);n<-length(pr$id)
if(n>=3){
  ptab<-stats[stats$analysis==main&stats$cohort=='Overall'&stats$scale=='Fraction',];ptab<-ptab[match(cell,ptab$cell),];sig<-ifelse(ptab$BH_FDR<.001,'***',ifelse(ptab$BH_FDR<.01,'**',ifelse(ptab$BH_FDR<.05,'*','ns')));sig[is.na(sig)]<-'NA'
  vals<-unlist(lapply(seq_along(cell),function(j)list(pr$normal[,j],pr$tumor[,j])),recursive=FALSE)
  pos<-rep(seq_along(cell)*3,each=2)+rep(c(-.5,.5),22);pal<-c('#4C78A8','#E07B39')
  pdf(file.path(out,'Fig2C_paired_fraction_BH.pdf'),width=15,height=6);par(mar=c(12,4.5,4,1));ymax<-max(pr$normal,pr$tumor);boxplot(vals,at=pos,xaxt='n',col=rep(pal,22),outline=FALSE,ylab='Relative fraction',ylim=c(0,max(.01,ymax*1.20)),main=paste(main,'|',n,'complete patient pairs'),boxwex=.78);axis(1,at=seq_along(cell)*3,labels=cell,las=2,cex.axis=.78);text(seq_along(cell)*3,max(.01,ymax*1.08),sig,cex=.85);legend('topright',c('Normal','Tumor'),fill=pal,bty='n');mtext('Paired Wilcoxon; BH-FDR across 22 cell types',side=3,line=.2,cex=.8);dev.off()
}
if(nrow(M)>0){
  d<-meta[match(rownames(M),meta$gsm),];ord<-order(d$group,d$cohort,d$gsm);d<-d[ord,];m<-M[ord,,drop=FALSE];m<-m/rowSums(m)
  pdf(file.path(out,'Fig2D_composition_all_available.pdf'),width=14,height=6);par(mar=c(3,4,3,13),xpd=TRUE);cols<-hcl.colors(22,'Dynamic');bp<-barplot(t(m),col=cols,border=NA,space=0,ylim=c(0,1.08),ylab='Relative fraction',main=paste('Immune composition:',main));for(gr in levels(meta$group)){i<-which(d$group==gr);if(length(i))text(mean(bp[i]),1.035,paste0(gr,' (n=',length(i),')'),cex=.8)};legend('topright',inset=c(-.39,0),legend=cell,fill=cols,cex=.67,bty='n');dev.off()
  # Export downstream WGCNA input; do not claim module correlations updated without module eigengenes.
  write_tsv(data.frame(sample=meta$sample[match(rownames(M),meta$gsm)],M,check.names=FALSE),'10_immune_fractions_for_downstream.tsv')
  CM<-suppressWarnings(cor(clr(M,1e-6),method='spearman'));write_tsv(data.frame(cell=rownames(CM),CM,check.names=FALSE),'11_CLR_Spearman_descriptive.tsv')
  pdf(file.path(out,'Fig2E_CLR_correlation.pdf'),width=11,height=10);par(mar=c(12,12,3,2));image(seq_len(22),seq_len(22),t(CM),zlim=c(-1,1),col=colorRampPalette(c('#3569A4','white','#C34D38'))(101),axes=FALSE,xlab='',ylab='',main=paste('Descriptive CLR Spearman correlations:',main));axis(1,at=1:22,labels=cell,las=2,cex.axis=.68);axis(2,at=1:22,labels=cell,las=2,cex.axis=.68);box();dev.off()
}
if(!is.null(stats)){
  s<-stats[stats$cohort=='Overall'&stats$scale=='Fraction',];if(nrow(s) && length(unique(s$analysis)) >= 2){
    nm<-unique(s$analysis);mat<-matrix(NA_real_,22,length(nm),dimnames=list(cell,nm));fdr<-mat
    for(j in seq_along(nm)){z<-s[s$analysis==nm[j],];mat[,j]<-z$median_paired_difference[match(cell,z$cell)];fdr[,j]<-z$BH_FDR[match(cell,z$cell)]}
    lim<-max(abs(mat),na.rm=TRUE);if(!is.finite(lim)||lim==0)lim<-.01
    pdf(file.path(out,'FigS_sensitivity_paired_effects.pdf'),width=max(7,3+2*length(nm)),height=8);par(mar=c(6,12,3,2));image(seq_along(nm),seq_len(22),t(mat[22:1,,drop=FALSE]),zlim=c(-lim,lim),col=colorRampPalette(c('#3569A4','white','#C34D38'))(101),axes=FALSE,xlab='',ylab='',main='Median paired difference: Tumor - Normal');axis(1,at=seq_along(nm),labels=nm,las=2,cex.axis=.8);axis(2,at=1:22,labels=rev(cell),las=2,cex.axis=.75);for(j in seq_along(nm))for(i in 1:22)if(is.finite(mat[i,j]))text(j,23-i,sprintf('%.3f%s',mat[i,j],ifelse(!is.na(fdr[i,j])&&fdr[i,j]<.05,'*','')),cex=.65);box();mtext('* BH-FDR < 0.05; fraction units',side=3,line=.2,cex=.8);dev.off()
  }
}
notes<-c(paste('Main available analysis:',main),paste('Original retained:',sum(meta$original_retained),'of',nrow(meta)),paste('Verified patient IDs:',sum(!is.na(meta$patient_id))),if(is.null(full))'BLOCKER: No unfiltered CIBERSORT output. All-sample / P-threshold sensitivity analyses have NOT been performed.' else if(!full$has_p)'BLOCKER: Full output missing deconvolution P-values; threshold comparisons unavailable.' else 'Full-file analyses use valid returned fractions; see sample counts and missing P-values.', 'Original exclusion reason is not proven by absence from filtered output.', 'If rerun deconvolution differs from original settings, original-retained vs rerun is not a pure threshold comparison; compare thresholds within full-file outputs.', 'Paired analyses use complete verified pairs; singletons are excluded from paired tests but included in descriptive composition.', 'Clinical covariates only compared if supplied; PCA/gene expression are not clinical characteristics.', 'CLR is relative and correlations do not establish cell interactions.', 'No WGCNA reanalysis performed: supply original module eigengenes or network inputs and reassess using the revised sample set.', 'Review patient IDs and tissue labels against source metadata before publication.', 'BH is applied separately within each 22-test family (analysis/cohort/scale); global permutation P values are descriptive sensitivity results.', 'Do not interpret low CIBERSORT P as an individual cell-specific confidence score.')
writeLines(notes,file.path(out,'00_README_status.txt'));capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'));cat(paste(notes,collapse='\n'),'\nResults: ',normalizePath(out),'\n')
