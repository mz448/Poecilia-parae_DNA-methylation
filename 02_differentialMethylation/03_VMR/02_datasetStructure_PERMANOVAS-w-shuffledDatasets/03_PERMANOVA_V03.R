#!/usr/bin/env Rscript

# DATE:     20261121
# AUTHOR:   MZF
# SCRIPT:   03_PERMANOVA_V03.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#           Run the PERMANOVA tests for 3 factors on VMRs from one dataset.
#               ~phenotype
#               ~sex
#               ~morph
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# Usage: Rscript 03_PERMANOVA_V03.R dataset methylation_table.tsv output_dir
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
suppressPackageStartupMessages({library(data.table);library(vegan)})
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=3L) stop('Usage: Rscript 03_PERMANOVA_V03.R dataset methylation_table.tsv output_dir')
dataset<-args[1]; path<-args[2]; out<-args[3]
if(!file.exists(path))stop('Missing input: ',path)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dt<-fread(path,na.strings=c('NA','.'))
meth_cols<-grep('^meth_ppar',names(dt),value=TRUE)
expected <- c(sprintf('pparfmem%03d',1:3),sprintf('pparimem%03d',10:12),sprintf('pparpmem%03d',4:6),sprintf('pparymem%03d',7:9))
ids<-sub('^meth_','',meth_cols)
if(length(ids)!=12L || !setequal(ids,expected) || anyDuplicated(ids))stop('Unexpected methylation sample columns')
if(!'n_meth_nonNA_samples'%in%names(dt))stop('Missing n_meth_nonNA_samples')
n_total<-nrow(dt)
# Verify the precomputed completeness count to catch corrupt data.
measured<-as.matrix(dt[,..meth_cols]);storage.mode(measured)<-'numeric'
if(any(rowSums(is.finite(measured)) != dt$n_meth_nonNA_samples))stop('Completeness count differs from observed data')
dt<-dt[n_meth_nonNA_samples==12L]
n_kept<-nrow(dt)
if(n_kept<2L)stop('Too few complete VMRs in ',dataset)
m<-as.matrix(dt[,..meth_cols]);storage.mode(m)<-'numeric';if(any(!is.finite(m)))stop('Nonfinite methylation')
rownames(m)<-if('vmr_id'%in%names(dt))dt$vmr_id else paste0('VMR',seq_len(nrow(m)))
m<-t(m);rownames(m)<-ids
# Biological identity is fixed for all real and shuffled VMR sets.
metadata<-data.frame(sample=ids,sex=ifelse(grepl('^pparfmem',ids),'female','male'),
  phenotype=ifelse(grepl('^pparfmem',ids),'female',ifelse(grepl('^pparimem',ids),'immaculata',ifelse(grepl('^pparpmem',ids),'parae','yellow'))),
  stringsAsFactors=FALSE)
metadata$male_morph<-ifelse(metadata$sex=='male',metadata$phenotype,NA_character_)
metadata$sex<-factor(metadata$sex,levels=c('female','male'))
metadata$phenotype<-factor(metadata$phenotype,levels=c('female','immaculata','parae','yellow'))
metadata$male_morph<-factor(metadata$male_morph,levels=c('immaculata','parae','yellow'))
rownames(metadata)<-metadata$sample
write.csv(metadata,file.path(out,paste0('PERMANOVA.metadata.',dataset,'.csv')),row.names=FALSE)
set.seed(123)
# Each model is fit separately, matching V02 (no joint model, all groups balanced except sex).
fit_test<-function(model,meta,term,n_samples) {
  set.seed(123)
  # result<-adonis2(model,data=meta,permutations=9999)
  result <- adonis2(
    model,
    data = meta,
    permutations = 9999,
    by = "terms"
  )
  tab<-as.data.frame(result)
  if(!(term%in%rownames(tab)))stop('Missing term ',term,' in adonis2 output')
  row<-tab[term,,drop=FALSE]
  data.table(dataset=dataset,model=term,n_samples=n_samples,n_vmrs_total=n_total,
    n_vmrs_complete=n_kept,df=as.numeric(row$Df),sum_of_squares=as.numeric(row$SumOfSqs),
    R2=as.numeric(row$R2),pseudo_F=as.numeric(row$F),p_value=as.numeric(row[['Pr(>F)']]),
    n_permutations=9999L)
}
all_dist<-dist(m,method='euclidean')
male_meta<-droplevels(metadata[metadata$sex=='male',,drop=FALSE])
male_dist<-dist(m[metadata$sex=='male',,drop=FALSE],method='euclidean')
a<-fit_test(all_dist ~ phenotype,metadata,'phenotype',12L)
b<-fit_test(all_dist ~ sex,metadata,'sex',12L)
c<-fit_test(male_dist ~ male_morph,male_meta,'male_morph',9L)
results<-rbindlist(list(a,b,c))
fwrite(results,file.path(out,paste0('PERMANOVA.results.',dataset,'.tsv')),sep='\t',na='NA')
# PERMDISP diagnostics retain original V02 design; sample distances are also written.
run_disp<-function(dist_obj,grp,model_label,bias_adjust=FALSE) {
  fit<-betadisper(dist_obj,grp,type='median',bias.adjust=bias_adjust)
  set.seed(123)
  res<-permutest(fit,permutations=9999)
  tab<-as.data.frame(res$tab)
  tab$term<-rownames(tab)
  setDT(tab)
  tab[,`:=`(dataset=dataset,model=model_label,n_vmrs_complete=n_kept)]
  fwrite(tab,file.path(out,paste0('PERMDISP.',model_label,'.results.',dataset,'.tsv')),sep='\t',na='NA')
  distances<-data.table(dataset=dataset,model=model_label,sample=labels(dist_obj),
    group=as.character(grp),distance_to_median=as.numeric(fit$distances))
  fwrite(distances,file.path(out,paste0('PERMDISP.',model_label,'.sample_distances.',dataset,'.tsv')),sep='\t',na='NA')
  # Group-mean distances, as previously reported by the pipeline.
  means<-distances[,.(mean_distance_to_median=mean(distance_to_median)),by=.(dataset,model,group)]
  fwrite(means,file.path(out,paste0('PERMDISP.',model_label,'.group_distances.',dataset,'.tsv')),sep='\t',na='NA')
}
run_disp(all_dist,metadata$sex,'sex',bias_adjust=TRUE)
run_disp(male_dist,male_meta$male_morph,'male_morph',bias_adjust=FALSE)
cat('Dataset: ',dataset,' | VMRs: ',n_total,' | Complete VMRs: ',n_kept,'\n',sep='')
print(results[,.(model,R2,pseudo_F,p_value)])
