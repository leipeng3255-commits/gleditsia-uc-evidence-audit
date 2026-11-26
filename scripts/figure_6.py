"""Plot shared 205-gene signal and original donor-model diagnostics."""
from fig567_export import DIAGNOSTIC as P,save,plt,np,pd
from matplotlib.ticker import FixedLocator,FuncFormatter
files=['frozen_effectmatched_common_scores.csv','reproduced_original_coefficients.csv','common_joint_model_coefficients.csv','key_diagnostic_summary.csv','leave_one_subject_out_influence.csv']
scores,coef,joint,summ,loo=[pd.read_csv(P/f) for f in files]
blue='#00699E'; orange='#B65F00'; gray='#565656'
keys=[('healing','adjusted_association'),('remission','adjusted_association'),('healing','primary_interaction'),('remission','primary_interaction')]
labels=['Healing\nassociation','Remission\nassociation','Healing\ninteraction','Remission\ninteraction']
panel_b=[]; panel_d=[]
fig,axs=plt.subplots(2,2,figsize=(190/25.4,205/25.4))
fig.subplots_adjust(left=.123,right=.974,bottom=.10,top=.95,wspace=.65,hspace=.52)

ax=axs[0,0]
ax.scatter(scores.score,scores.common,s=9,facecolors='none',edgecolors=blue,linewidths=.45,alpha=.6)
r=np.corrcoef(scores.score,scores.common)[0,1]
ax.text(.03,.97,f'{len(scores)} participants\nPearson r = {r:.4f}',transform=ax.transAxes,va='top',fontsize=8.3)
ax.set(xlabel='Candidate score (SD across 550)',ylabel='Common reference score (SD across 550)',title='A   Shared expression variation')
ax.set_xlim(float(min(scores.score.min(),scores.common.min()))-.15,float(max(scores.score.max(),scores.common.max()))+.15)
ax.set_ylim(ax.get_xlim())
ax=axs[0,1]
for i,e in enumerate(['healing','remission']):
 for j,kind in enumerate(['Original adjusted','Adjusted + common']):
  row=coef[(coef.endpoint==e)&(coef.model=='adjusted_association')&(coef.term=='score')].iloc[0] if j==0 else joint[(joint.endpoint==e)&(joint.term=='score')].iloc[0]
  v=float(row.OR);lo=float(row.lower);hi=float(row.upper)
  ax.errorbar(v,i+(-.13 if j==0 else .13),xerr=[[v-lo],[hi-v]],fmt='o' if j==0 else 's',color=blue if j==0 else orange,ms=4,capsize=2,lw=1,label=kind if i==0 else None)
  panel_b.append({'endpoint':e,'model':kind,'OR':v,'lower':lo,'upper':hi})
ax.set_yticks([0,1],['Healing\n(n = 542)','Remission\n(n = 550)']);ax.set_ylim(1.5,-.85)
ax.set_xscale('log');ax.set_xlim(.12,12);ax.xaxis.set_major_locator(FixedLocator([.2,.5,1,2,5,10]));ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:g}'));ax.minorticks_off()
ax.axvline(1,color=gray,lw=.7,ls='--');ax.set(xlabel='Candidate OR (95% Wald CI; log scale)',title='B   Conditional association')
ax.legend(loc='upper right',frameon=True,framealpha=1,facecolor='white',edgecolor='none',ncol=1,handlelength=1.2)
ax=axs[1,0];rng=np.random.default_rng(20261030)
for i,(e,m) in enumerate(keys):
 z=loo[(loo.endpoint==e)&(loo.model==m)];ax.scatter(z.delta_full_se,np.full(len(z),i)+rng.uniform(-.15,.15,len(z)),s=7,marker='o' if i<2 else 's',facecolors='none',edgecolors=blue if i<2 else orange,linewidths=.35,alpha=.35)
ax.set_yticks(range(4),labels);ax.set_ylim(3.5,-.5);ax.axvline(0,color=gray,ls='--',lw=.7);ax.set_xlim(-.45,.55)
ax.set(xlabel='Deletion coefficient shift / full-fit SE',title='C   Patient deletion')
ax.set_ylim(3.55,-.90)
ax.text(.98,.96,f'{len(loo):,} refits; {int(loo.sign_changed.sum())} sign reversals',ha='right',va='top',transform=ax.transAxes,fontsize=8.3,bbox=dict(facecolor='white',edgecolor='none',pad=1))
ax=axs[1,1]
for i,(e,m) in enumerate(keys):
 term='score' if m=='adjusted_association' else 'active:score'
 row=coef[(coef.endpoint==e)&(coef.model==m)&(coef.term==term)].iloc[0]; bs=summ[(summ.endpoint==e)&(summ.model==m)].iloc[0];v=float(row.OR)
 for j,kind in enumerate(['Wald','Bootstrap percentile']):
  lo=float(row.lower) if j==0 else float(bs.bootstrap_OR_lower); hi=float(row.upper) if j==0 else float(bs.bootstrap_OR_upper)
  ax.errorbar(v,i+(-.13 if j==0 else .13),xerr=[[v-lo],[hi-v]],fmt='o' if j==0 else 's',color=blue if j==0 else orange,ms=4,capsize=2,lw=1,label=kind if i==0 else None)
  panel_d.append({'endpoint':e,'model':m,'interval':kind,'full_fit_estimate':v,'lower':lo,'upper':hi})
ax.set_yticks(range(4),labels);ax.set_ylim(3.5,-1.5)
ax.set_xscale('log');ax.set_xlim(.32,3.2);ax.xaxis.set_major_locator(FixedLocator([.4,.5,1,2,3]));ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:g}'));ax.minorticks_off();ax.axvline(1,color=gray,ls='--',lw=.7)
ax.set(xlabel='OR (association) or OR ratio (interaction)\n95% interval; log scale',title='D   Conditional uncertainty')
ax.legend(loc='upper right',frameon=True,framealpha=1,facecolor='white',edgecolor='none',ncol=1,handlelength=1.2)

for ax in axs.flat:ax.title.set_fontweight('bold')
assert len(scores)==550 and scores.gsm.is_unique
assert len(loo)==2184 and not loo.sign_changed.any()
assert all(summ.bootstrap_usable==1000)
assert np.all(np.isfinite(loo.delta_full_se)) and loo.delta_full_se.min()>-.45 and loo.delta_full_se.max()<.55
assert all(.12 < point['lower'] <= point['upper'] < 12 for point in panel_b)
assert all(.32 < point['lower'] <= point['upper'] < 3.2 for point in panel_d)
save(fig,6,[P/f for f in files],dict(n=len(scores),shared_score_r=r,conditional_estimates=panel_b,influence_fits=len(loo),influence_max_abs_se=loo.delta_full_se.abs().max(),sign_reversals=int(loo.sign_changed.sum()),intervals=panel_d))
