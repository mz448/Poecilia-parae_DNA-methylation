#!/usr/bin/env Rscript

# DATE:     20261121
# AUTHOR:   MZF
# SCRIPT:   04_compilePermanova_V02.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
# Combine real + 9 shuffled PERMANOVA tests and summarize shuffled R2/pseudo-F.
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=3L)stop('Usage: Rscript 04_compilePermanova_V02.R dmr_sets.tsv results_root summary_out_dir')
map<-fread(args[1]);root<-args[2];out<-args[3]
if(!all(c('condition','contrast','set')%in%names(map)))stop('Mapping table needs condition,contrast,set')
sets<-unique(map$set)
if(!('real'%in%sets) || length(sets)!=10L || any(table(map$set)!=6L))stop('Expected real plus 9 shuffled sets, six contrasts each')
shuffled<-setdiff(sets,'real')
if(!all(grepl('^pseudomorphs_[0-9]{2}_[0-9]{2}_[0-9]{2}$',shuffled)))stop('Unexpected shuffled dataset names')
get_result<-function(s) {
 f<-file.path(root,s,'permanova',paste0('PERMANOVA.results.',s,'.tsv'))
 if(!file.exists(f)) stop('PERMANOVA output missing: ',f)
 x<-fread(f)
 required<-c('dataset','model','n_samples','n_vmrs_total','n_vmrs_complete','R2','pseudo_F','p_value')
 if(length(setdiff(required,names(x))))stop('Missing PERMANOVA result columns in ',f)
 if(nrow(x)!=3L || !setequal(x$model,c('phenotype','sex','male_morph')) || anyDuplicated(x$model))stop('Unexpected model rows in ',f)
 if(any(x$dataset!=s))stop('Incorrect dataset in ',f)
 x
}
all<-rbindlist(lapply(sets,get_result),use.names=TRUE,fill=TRUE)
all[,dataset_type:=ifelse(dataset=='real','real','balanced_shuffled')]
setcolorder(all,c('dataset','dataset_type',setdiff(names(all),c('dataset','dataset_type'))))
ref<-all[dataset_type=='balanced_shuffled',.(n_datasets=.N,
 Mean_R2=mean(R2),SD_R2=sd(R2),Min_R2=min(R2),Max_R2=max(R2),
 Mean_pseudo_F=mean(pseudo_F),SD_pseudo_F=sd(pseudo_F),
 Mean_n_vmrs_complete=mean(n_vmrs_complete),SD_n_vmrs_complete=sd(n_vmrs_complete)),by=model]
if(any(ref$n_datasets!=9L))stop('Expected nine shuffled observations per model')
real<-all[dataset=='real',.(model,Real_R2=R2,Real_pseudo_F=pseudo_F,
 Real_p_value=p_value,Real_n_vmrs_complete=n_vmrs_complete)]
comp<-merge(real,ref,by='model')
comp[,`:=`(R2_difference=Real_R2-Mean_R2,
 R2_standardized_difference=ifelse(SD_R2>0,(Real_R2-Mean_R2)/SD_R2,NA_real_),
 R2_real_to_shuffled_ratio=ifelse(Mean_R2>0,Real_R2/Mean_R2,NA_real_),
 Shuffled_lower_1SD_R2=pmax(0,Mean_R2-SD_R2),
 Shuffled_upper_1SD_R2=pmin(1,Mean_R2+SD_R2),
 pseudo_F_difference=Real_pseudo_F-Mean_pseudo_F,
 pseudo_F_standardized_difference=ifelse(SD_pseudo_F>0,(Real_pseudo_F-Mean_pseudo_F)/SD_pseudo_F,NA_real_),
 pseudo_F_real_to_shuffled_ratio=ifelse(Mean_pseudo_F>0,Real_pseudo_F/Mean_pseudo_F,NA_real_))]
comp[,sort_order:=match(model,c('phenotype','sex','male_morph'))]
setorder(comp,sort_order);comp[,sort_order:=NULL]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
f1<-file.path(out,'PERMANOVA.all10Datasets.tsv');f2<-file.path(out,'PERMANOVA.realVsShuffled.globalSummary.tsv')
fwrite(all,f1,sep='\t',na='NA');fwrite(comp,f2,sep='\t',na='NA')
cat('Saved ',f1,' (',nrow(all),' rows)\n',f2,' (',nrow(comp),' rows)\n',sep='')
print(comp[,.(model,Real_R2,Mean_R2,SD_R2,R2_standardized_difference)])
