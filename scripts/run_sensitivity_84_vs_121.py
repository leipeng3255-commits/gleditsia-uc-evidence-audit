"""Post hoc sensitivity analyses. Use the original patient bootstrap index pairs."""
from baseline import ROOT,OUT,gate,std,logistic
import numpy as np,pandas as pd
from math import erfc,sqrt
import json,subprocess,tempfile
from pathlib import Path
d=gate()
rng=np.random.default_rng(2026)
names=d.g.index.to_numpy()
strict=d.strict
raw=ROOT/'inputs/chemical'
edges=pd.read_csv(raw/'all_tier_edges.csv')
tiers=pd.read_csv(raw/'annotation_tier_membership.csv').set_index('record_id')
all_edges=edges.loc[edges.stage.eq('All annotations')].copy()
strict_edges=all_edges.loc[all_edges.record_id.map(tiers.tier_4)]
quercetin=tiers.index[tiers.annotation_name.str.casefold().eq('quercetin') & tiers.tier_4]
qmol=strict_edges[strict_edges.record_id.isin(quercetin)].compound.unique()
assert len(qmol)==1
other=strict_edges[~strict_edges.compound.isin(qmol)]
quer=set(names[strict])-set(other.gene)
assert len(quer)==32
qonly=np.isin(names,list(quer))
pd.DataFrame({'gene':sorted(quer),'strict_only_via':qmol[0]}).to_csv(OUT/'quercetin_only.csv',index=False)
rows=[]
def add(analysis,term,metric,value):
    rows.append((analysis,term,metric,float(value)))
def add_interval(analysis,term,measure,values):
    lo,hi=np.quantile(values,[.025,.975])
    add(analysis,term,measure+'_lo',lo);add(analysis,term,measure+'_hi',hi)
# R stores one-based indices; local frozen file shares original seeds and sample identifiers.
with tempfile.TemporaryDirectory(dir=OUT) as tmp:
    dest=Path(tmp)/'draws.bin'; ids=Path(tmp)/'samples.txt'
    subprocess.run(['Rscript','-e','a=commandArgs(TRUE);x=readRDS(a[1]);stopifnot(identical(dim(x$rows),c(542L,5000L)));writeBin(as.integer(x$rows),a[2],size=4,endian="little");writeLines(x$gsm,a[3])',str(ROOT/'inputs/paired_patient_indices.rds'),str(dest),str(ids)],check=True)
    assert ids.read_text().splitlines()==list(d.p.index[d.mask])
    inds=np.fromfile(dest,dtype='<i4').reshape(5000,542)-1
assert inds.min()==0 and inds.max()==541
weight=np.array([np.bincount(i,minlength=542) for i in inds])
anchors=np.isin(names,['EGFR','PTPN2'])
assert anchors.sum()==2 and (anchors&strict).sum()==1
schemes={'original':(strict,~strict),'LOCO_A':(strict&~qonly,(~strict)|qonly),'LOCO_B':(strict&~qonly,~strict),'anchors_removed':(strict&~anchors,(~strict)&~anchors)}
profiles={}
coefs={}
for a,(ma,mb) in schemes.items():
    pair=[]
    for term,mask in zip(['strict','remainder'],[ma,mb]):
        X=d.design(d.score(mask))
        key=mask.tobytes()
        if key not in profiles:
            b=logistic(X,d.y)[0][-1]
            draw=np.array([logistic(X,d.y,w)[0][-1] for w in weight])
            profiles[key]=(b,draw)
        b,draw=profiles[key]
        add(a,term,'genes',mask.sum());add(a,term,'beta',b);add(a,term,'OR',np.exp(b))
        add_interval(a,term,'beta_boot',draw);add_interval(a,term,'OR_boot',np.exp(draw))
        pair.append((b,draw))
    delta=pair[0][0]-pair[1][0]
    differences=pair[0][1]-pair[1][1]
    add(a,'contrast','delta',delta);add_interval(a,'contrast','delta_boot',differences)
    coefs[a]=delta
    pd.DataFrame(dict(draw=np.arange(1,5001),strict_beta=pair[0][1],remainder_beta=pair[1][1],delta=differences)).to_csv(OUT/(a+'_paired.csv.gz'),index=False)
# VIF uses the complete-case design, all non-intercept predictors profiled.
a,b=d.score(strict),d.score(~strict)
for scale in ['raw','SD550']:
    common,contrast=(a+b)/2,a-b
    if scale=='SD550':common,contrast=std(common),std(contrast)
    X=np.column_stack([d.cov,common[d.mask],contrast[d.mask]])
    beta,var,ll=logistic(X,d.y)
    nested,vc,ll0=logistic(X[:,:-1],d.y)
    lr=2*(ll-ll0); model='joint_'+scale
    assert lr>=0
    add(model,'full_vs_mean','LRT',lr);add(model,'full_vs_mean','p_LRT',erfc(sqrt(lr/2)))
    for i,t in enumerate(['intercept','active','Mayo_score','anti_tnf','mean','difference']):
        if i==0:continue
        rX=np.delete(X,i,axis=1);v=X[:,i]
        resid=v-rX@np.linalg.lstsq(rX,v,rcond=None)[0]
        add(model,t,'VIF',np.sum((v-v.mean())**2)/(resid@resid))
        if i>=4:
            se=np.sqrt(var[i,i]);lo,hi=beta[i]+np.array([-1,1])*1.95996398454*se
            for k,val in [('beta',beta[i]),('OR',np.exp(beta[i])),('OR_Wald_lo',np.exp(lo)),('OR_Wald_hi',np.exp(hi)),('p_Wald',erfc(abs(beta[i]/se)/sqrt(2)))]:add(model,t,k,val)
    add(model,'mean_only','beta',nested[-1]);add(model,'mean_only','OR',np.exp(nested[-1]))
# Sampling unit is a unique post-quarantine compound, not an annotation row or gene.
pool=sorted(set(all_edges.compound));selected=set(strict_edges.compound)
adj=np.array([np.isin(names,all_edges.loc[all_edges.compound.eq(c),'gene']) for c in pool])
assert np.array_equal(adj[[c in selected for c in pool]].any(0),strict)
assert len(pool)==117 and len(selected)==17 and adj.any(1).sum()==104
perms=[]
for i in range(2000):
    selection=rng.choice(len(pool),len(selected),replace=False)
    mask=adj[selection].any(0)
    assert 0<mask.sum()<len(names)
    ca=logistic(d.design(d.score(mask)),d.y)[0][-1];cb=logistic(d.design(d.score(~mask)),d.y)[0][-1]
    perms.append((i+1,';'.join(pool[j] for j in selection),mask.sum(),ca,cb,ca-cb))
ref=pd.DataFrame(perms,columns=['draw','compounds','n_strict','beta_strict','beta_remainder','delta'])
ref.to_csv(OUT/'compound_block_draws.csv.gz',index=False)
add_interval('compound_block','contrast','delta_reference',ref.delta)
for k,v in [('percentile',100*((ref.delta<coefs['original']).mean()+.5*(ref.delta==coefs['original']).mean())),('draws',len(ref)),('pool',len(pool)),('sampled',len(selected)),('min_genes',ref.n_strict.min()),('median_genes',ref.n_strict.median()),('max_genes',ref.n_strict.max())]:add('compound_block','reference',k,v)
df=pd.DataFrame(rows,columns=['analysis','term','metric','value'])
assert np.isfinite(df.value).all() and not df.iloc[:,:3].duplicated().any()
df.to_csv(OUT/'sensitivity_full_precision.csv',index=False)
df.to_csv(OUT/'sensitivity_84_vs_121_summary.csv',index=False,float_format='%.4f')
def fmt(x):return str(x).replace('_',r'\_')
md=['| Analysis | Term | Statistic | Estimate |','|---|---|---|---:|']
tex=[r'\begin{longtable}{lllr}',r'\toprule Analysis & Term & Statistic & Estimate \\',r'\midrule\endhead']
for rec in df.itertuples():
    md.append(f'| {rec.analysis} | {rec.term} | {rec.metric} | {rec.value:.4f} |')
    tex.append(' & '.join([fmt(rec.analysis),fmt(rec.term),fmt(rec.metric),f'{rec.value:.4f}'])+r' \\')
tex += [r'\bottomrule',r'\end{longtable}']
(OUT/'sensitivity_table.md').write_text('\n'.join(md)+'\n')
(OUT/'sensitivity_table.tex').write_text('\n'.join(tex)+'\n')
print(df[(df.metric.isin(['delta','delta_boot_lo','delta_boot_hi','p_LRT','percentile','delta_reference_lo','delta_reference_hi']))].to_string(index=False))
