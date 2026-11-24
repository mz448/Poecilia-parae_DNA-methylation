#!/usr/bin/env Rscript

# DATE:     20261121
# AUTHOR:   MZF
# SCRIPT:   02_assembleMethylation_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
# Assemble per-VMR mapping data into sample, morph-mean, and combined tables.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop('Usage: Rscript 02_assembleMethylation_V01.R DATASET mapped_output_dir')
dataset <- args[1]; out <- args[2]
files <- sort(list.files(file.path(out,'mapped'), pattern='^ppar[fipy]mem[0-9]{3}\\.vmr_meanMeth_meanCov\\.tsv$', full.names=TRUE))
if (length(files)!=12L) stop('Expected 12 mapped sample files, found ',length(files))
ids <- sub('\\.vmr_meanMeth_meanCov\\.tsv$','',basename(files))
expected <- c(sprintf('pparfmem%03d',1:3),sprintf('pparimem%03d',10:12),sprintf('pparpmem%03d',4:6),sprintf('pparymem%03d',7:9))
if (!setequal(ids,expected) || anyDuplicated(ids)) stop('Sample IDs are missing, unexpected or duplicated')
files <- files[match(expected,ids)]; ids <- expected
mapped <- lapply(files,function(f) {
 x <- fread(f,header=FALSE,na.strings=c('NA','.'))
 if(ncol(x)!=7L) stop('Invalid map format in ',f)
 setnames(x,c('chr','start','end','vmr_id','dmr_ids','meth','cov'))
 x[,`:=`(chr=as.character(chr),vmr_id=as.character(vmr_id),dmr_ids=as.character(dmr_ids))]
 x
})
first <- mapped[[1L]]
keycols <- c('chr','start','end','vmr_id','dmr_ids')
if(anyDuplicated(first$vmr_id)) stop('VMR IDs not unique')
for(j in seq_along(mapped)) {
 if(!identical(mapped[[j]][,..keycols],first[,..keycols])) stop('Coordinate / ID mismatch in ',files[j])
}
dt <- copy(first[,..keycols])
for(j in seq_along(mapped)) {
 dt[, (paste0('cov.score_',ids[j])) := as.numeric(mapped[[j]]$cov)]
 dt[, (paste0('meth_',ids[j])) := as.numeric(mapped[[j]]$meth)]
}
cov_cols <- paste0('cov.score_',ids); meth_cols <- paste0('meth_',ids)
dt[,`:=`(n_dmrs=lengths(strsplit(dmr_ids,',',fixed=TRUE)),
         chromosome_type=ifelse(chr=='Parae_12','Sex_Ch','Autosome'))]
dt[,n_meth_nonNA_samples:=rowSums(!is.na(as.matrix(.SD))),.SDcols=meth_cols]
setcolorder(dt,c('chr','start','end',cov_cols,meth_cols,'vmr_id','n_dmrs','dmr_ids','chromosome_type','n_meth_nonNA_samples'))
name1 <- file.path(out,paste0('vmr.',dataset,'.sample_observed-methylation.tsv'))
fwrite(dt,name1,sep='\t',na='NA')
morph_groups <- list(female=grep('^pparfmem',ids,value=TRUE),immaculata=grep('^pparimem',ids,value=TRUE),parae=grep('^pparpmem',ids,value=TRUE),yellow=grep('^pparymem',ids,value=TRUE))
if(any(lengths(morph_groups)!=3L)) stop('Each biological morph/sex group needs 3 samples')
mean_no_na <- function(m) {v <- rowMeans(m,na.rm=TRUE); v[!is.finite(v)] <- NA_real_;v}
for(g in names(morph_groups)) {
 ss <- morph_groups[[g]]
 dt[,(paste0('meth_',g)):=mean_no_na(as.matrix(.SD)),.SDcols=paste0('meth_',ss)]
 dt[,(paste0('cov.score_',g)):=mean_no_na(as.matrix(.SD)),.SDcols=paste0('cov.score_',ss)]
}
groups <- names(morph_groups)
cvmeans <- paste0('cov.score_',groups); mmeans <- paste0('meth_',groups)
dt[,n_meth_nonNA:=rowSums(!is.na(as.matrix(.SD))),.SDcols=mmeans]
morph <- dt[,c('chr','start','end',cvmeans,mmeans,'vmr_id','n_dmrs','dmr_ids','chromosome_type','n_meth_nonNA'),with=FALSE]
big <- dt[,c('chr','start','end',cvmeans,cov_cols,mmeans,meth_cols,'vmr_id','n_dmrs','dmr_ids','chromosome_type','n_meth_nonNA','n_meth_nonNA_samples'),with=FALSE]
name2<-file.path(out,paste0('vmr.',dataset,'.morph_observed.tsv'))
name3<-file.path(out,paste0('vmr.',dataset,'.morph_and_sample_observed.tsv'))
fwrite(morph,name2,sep='\t',na='NA');fwrite(big,name3,sep='\t',na='NA')
cat('Assembled ',nrow(dt),' VMRs from ',length(ids),' samples; complete cases ',sum(dt$n_meth_nonNA_samples==12L),'\n',sep='')
cat('Wrote:\n',name1,'\n',name2,'\n',name3,'\n')
