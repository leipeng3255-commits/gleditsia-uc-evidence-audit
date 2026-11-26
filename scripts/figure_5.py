"""Rebuild Fig. 5 from the frozen clinical outputs with independent participant and correlation checks."""
from fig567_export import CLINICAL as P, save, plt, np, pd
from matplotlib.ticker import ScalarFormatter, NullLocator
d=pd.read_csv(P/'clinical_score_samples.csv');c=pd.read_csv(P/'model_coefficients.csv');r=pd.read_csv(P/'matched_reference_model_results.csv');cor=pd.read_csv(P/'score_clinical_correlations.csv');m=pd.read_csv(P/'adjusted_probability_margins.csv')
ngenes=len(pd.read_csv(P/'frozen_candidate_genes.csv'))
orange='#B34D22';blue='#367A91';grey='#64748B';light='#CBD5E1'
fig,axs=plt.subplots(3,2,figsize=(190/25.4,230/25.4),layout='constrained',gridspec_kw={'height_ratios':[1,1.05,1.03]})


ax=axs[0,0];ax.axis('off');ax.set_title('A   Baseline biopsies',loc='left',weight='bold',pad=10)
rows=[]
for arm,label in [('Placebo','Placebo'),('UST130','UST 130 mg'),('UST6mgkg','UST 6 mg/kg')]:
 z=d[d.arm==arm];rows.append([label,str(len(z)),f'{int(z.healing.sum())}/{z.healing.count()}',f'{int(z.remission.sum())}/{z.remission.count()}'])
table=ax.table(cellText=rows,colLabels=['Arm','n','Heal.','Rem.'],cellLoc='center',loc='upper left',bbox=[0,.45,1,.43],colWidths=[.34,.13,.265,.265])
table.auto_set_font_size(False);table.set_fontsize(8.3)
for (row,col),cell in table.get_celld().items():
 cell.set_edgecolor('white');cell.set_facecolor('#EEF2F5' if row==0 else ('#FAFBFC' if row%2 else 'white'))
 if row==0:cell.set_text_props(weight='bold')
ax.text(0,.36,'Week-8 events / available participants\nHealing: 542 available; 8 missing\nRemission: 550 available; 0 missing',transform=ax.transAxes,fontsize=8,linespacing=1.5,va='top')


ax=axs[0,1];ax.set_title('B   Clinical measurements',loc='left',weight='bold',pad=10)
names=['Neutrophils_Epithelium','Mayo_score','Calprotectin','CRP','Neutrophils_LP','Disease_duration'];labels=['Epithelial neutrophils','Mayo score','Calprotectin','CRP','Lamina propria\nneutrophils','Disease duration']
v=cor.set_index('variable').loc[names]
ax.barh(range(6),v.rho,color=[orange if x=='Neutrophils_Epithelium' else grey for x in names],height=.58)
ax.set_yticks(range(6),labels);ax.invert_yaxis();ax.axvline(0,color='black',lw=.6);ax.set_xlim(-.17,.78);ax.set_xlabel('Spearman correlation')
for i,row in enumerate(v.itertuples()):ax.text(max(row.rho,0)+.016,i,f'{row.rho:.2f}  (n={row.n})',va='center',fontsize=8.3)

ax=axs[1,0];ax.set_title('C   Healing associations',loc='left',weight='bold',pad=10)
models=['treatment_only','adjusted_association','adjusted_same_complete_case','inflammation_association'];labels=['Treatment + score\n(n = 542)','+ Mayo / anti-TNF\n(n = 542)','Same subset\n(n = 448)','+ Inflammation\n(n = 448)']
for i,(model,label) in enumerate(zip(models,labels)):
 row=c[(c.endpoint=='healing')&(c.model==model)&(c.term=='score')].iloc[0]
 ax.errorbar(row.OR,i,xerr=[[row.OR-row.lower],[row.upper-row.OR]],fmt='o',color=orange,capsize=2,ms=4)
ax.axvline(1,color=grey,ls='--',lw=.7);ax.set_yticks(range(4),labels);ax.set_ylim(3.6,-.5);ax.set_xlim(.30,1.05);ax.set_xlabel('Odds ratio per 1 SD score (95% Wald CI)')

ax=axs[1,1];ax.set_title('D   Treatment interaction',loc='left',weight='bold',pad=10)
for i,end in enumerate(['healing','remission']):
 for offset,model,col,marker in [(-.12,'time_unambiguous_interaction',grey,'s'),(.12,'primary_interaction',blue,'o')]:
  row=c[(c.endpoint==end)&(c.model==model)&(c.term=='active:score')].iloc[0]
  ax.errorbar(row.OR,i+offset,xerr=[[row.OR-row.lower],[row.upper-row.OR]],fmt=marker,color=col,capsize=2,ms=4,label=('No clinical covariates' if model=='time_unambiguous_interaction' else '+ Mayo / anti-TNF history') if i==0 else None)
ax.axvline(1,color=grey,ls='--',lw=.7);ax.set_xscale('log');ax.set_xlim(.3,3.2);ax.set_xticks([.5,1,2,3]);ax.xaxis.set_major_formatter(ScalarFormatter());ax.xaxis.set_minor_locator(NullLocator());ax.set_yticks([0,1],['Healing\n(n=542)','Remission\n(n=550)']);ax.invert_yaxis();ax.set_ylim(1.97,-.45);ax.set_xlabel('Interaction OR ratio (95% Wald CI)');ax.legend(frameon=True,facecolor='white',edgecolor='none',framealpha=1,loc='lower left',fontsize=8.3)

ax=axs[2,0];ax.set_title('E   Matched gene sets',loc='left',weight='bold',pad=10)
val=r[(r.endpoint=='healing')&(r.model=='adjusted_association')].beta
obs=c[(c.endpoint=='healing')&(c.model=='adjusted_association')&(c.term=='score')].iloc[0].beta
counts,_,_=ax.hist(val,bins=25,color=light,edgecolor='white',linewidth=.4);ax.set_ylim(0,max(counts)*1.25);ax.axvline(obs,color=orange,lw=1.7,label='Candidate score')
ax.set(xlabel='Log odds ratio per 1 SD score',ylabel='Matched gene sets')
ax.text(.98,.98,f'{(val<=obs).mean()*100:.1f}% below candidate',transform=ax.transAxes,ha='right',va='top',fontsize=8.3,bbox=dict(facecolor='white',edgecolor='none',pad=1))


ax=axs[2,1];ax.set_title('F   Model-based healing',loc='left',weight='bold',pad=10)
for name,col,marker,off in [('Placebo probability',grey,'s',-.035),('UST probability',blue,'o',.035)]:
 z=m[(m.endpoint=='healing')&(m.estimand==name)].sort_values('score')
 ax.errorbar(z.score+off,z.estimate*100,yerr=np.vstack([(z.estimate-z.lower)*100,(z.upper-z.estimate)*100]),fmt=marker+'-',color=col,capsize=2,ms=4,label=name.split()[0])
ax.set(xlabel='Candidate score (SD)',ylabel='Adjusted probability (%)',xticks=[-1,0,1],ylim=(0,35));ax.legend(frameon=False,loc='upper right')


fig.get_layout_engine().set(h_pad=.06,w_pad=.06,hspace=.07,wspace=.05)

assert len(d)==550 and d.gsm.is_unique and d.participant_index.is_unique and ngenes==205
assert (d.healing.count(),d.healing.sum(),d.remission.count(),d.remission.sum())==(542,83,550,63)
for variable in names:
    pair=d[[variable,'score']].dropna()
    observed=pair.rank().corr().iloc[0,1]
    recorded=cor.loc[cor.variable==variable].iloc[0]
    assert len(pair)==recorded['n'] and abs(observed-recorded.rho)<1e-9
assert len(val)==1000 and np.isfinite(val).all()
displayed_c=c[c.endpoint.eq('healing') & c.term.eq('score') & c.model.isin(models)]
assert len(displayed_c)==4 and displayed_c.lower.min()>.30 and displayed_c.upper.max()<1.05
displayed_d=c[c.term.eq('active:score') & c.model.isin(['time_unambiguous_interaction','primary_interaction'])]
assert len(displayed_d)==4 and displayed_d.lower.min()>.3 and displayed_d.upper.max()<3.2
pm=m[m.endpoint.eq('healing') & m.estimand.isin(['Placebo probability','UST probability'])]
assert len(pm)==6 and pm.lower.min()>0 and pm.upper.max()<.35
sources=[P/f for f in ['clinical_score_samples.csv','model_coefficients.csv','matched_reference_model_results.csv','score_clinical_correlations.csv','adjusted_probability_margins.csv','frozen_candidate_genes.csv']]
save(fig,5,sources,dict(arms=rows,genes=ngenes,clinical_correlations=cor.to_dict('records'),marginal_rows=pm.to_dict('records'),healing_models=displayed_c.to_dict('records'),interaction_rows=displayed_d.to_dict('records'),reference_count=len(val),observed_healing_beta=float(obs),percentile=float(100*(val<=obs).mean())))
