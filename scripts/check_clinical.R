# Independent R calculation for figure-source and contrast verification.
ins='inputs/clinical'
p=read.csv(file.path(ins,'clinical_score_samples.csv'))
genes=read.csv(file.path(ins,'frozen_205_gene_groups.csv'))
z=as.matrix(read.csv(file.path(ins,'candidate_z_expression.csv.gz'),row.names=1,check.names=FALSE)[genes$gene,p$gsm])*genes$direction
strict=genes$group=='strict_84'
paths=read.csv('inputs/provenance/gene_annotation_activity_paths.csv')
strictpaths=subset(paths,strict_path==1)
qm=unique(strictpaths$molecule_chembl_id[tolower(strictpaths$reported_annotation)=='quercetin'])
only=setdiff(unique(strictpaths$gene),unique(strictpaths$gene[!strictpaths$molecule_chembl_id %in% qm]))
stopifnot(length(only)==32)
score=function(idx) as.vector(scale(colMeans(z[idx,,drop=FALSE])))
use=complete.cases(p[,c('healing','active','Mayo_score','anti_tnf')])
q=p[use,];y=q$healing;cov=cbind(1,q$active,q$Mayo_score,q$anti_tnf)
glmcoef=function(x,y) glm.fit(x,y,family=binomial(),control=glm.control(epsilon=1e-12))$coefficients
res=data.frame()
schemes=list(original=list(strict,!strict),LOCO_A=list(strict & !genes$gene %in% only,!strict | genes$gene %in% only),LOCO_B=list(strict & !genes$gene %in% only,!strict),anchors_removed=list(strict & !genes$gene %in% c("EGFR","PTPN2"),!strict & !genes$gene %in% c("EGFR","PTPN2")))
ix=readRDS('inputs/paired_patient_indices.rds')
stopifnot(identical(ix$gsm,q$gsm))
for(n in names(schemes)){
  sets=schemes[[n]]
  a=cbind(cov,score(sets[[1]])[use]);b=cbind(cov,score(sets[[2]])[use])
  expected=read.csv(file.path('results',paste0(n,'_paired.csv.gz')))
  take=unique(round(seq(1,5000,length.out=61)))
  err=sapply(take,function(i){
     j=ix$rows[,i];max(abs(c(tail(glmcoef(a[j,],y[j]),1),tail(glmcoef(b[j,],y[j]),1))-unlist(expected[i,c('strict_beta','remainder_beta')])))
  })
  res=rbind(res,data.frame(scenario=n,observed_delta=tail(glmcoef(a,y),1)-tail(glmcoef(b,y),1),max_error=max(err)))
}
stopifnot(max(res$max_error)<1e-7)
write.csv(res,'results/R_crosscheck.csv',row.names=FALSE)
a=score(strict);b=score(!strict)
m=as.numeric(scale((a+b)/2))[use];v=as.numeric(scale(a-b))[use]
joint=glm(y~q$active+q$Mayo_score+q$anti_tnf+m+v,family=binomial())
base=update(joint,.~.-v)
ref=read.csv('results/sensitivity_full_precision.csv')
current=subset(ref,analysis=='joint_SD550' & term=='full_vs_mean' & metric=='p_LRT')$value
stopifnot(abs(anova(base,joint,test='LRT')[2,'Pr(>Chi)']-current)<1e-9)
pc=read.csv('inputs/provenance/frozen_effectmatched_common_scores.csv')
stopifnot(identical(pc$gsm,p$gsm))
aux=lm(pc$score[use]~q$active+q$Mayo_score+q$anti_tnf+pc$common[use])
auxrem=lm(pc$score~p$active+p$Mayo_score+p$anti_tnf+pc$common)
write.csv(data.frame(r205_common=cor(pc$score,pc$common),VIF205_healing=1/(1-summary(aux)$r.squared),VIF205_remission=1/(1-summary(auxrem)$r.squared),mean_diff_r550=cor((a+b)/2,a-b),mean_diff_r542=cor(m,v)), 'results/common_component_recheck.csv',row.names=FALSE)
