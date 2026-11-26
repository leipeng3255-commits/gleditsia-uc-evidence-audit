"""Rebuild Figure 7 and the graphical abstract from frozen clinical, spectral and assay evidence.

Use --source-root for a release with scripts/, inputs/ and results/. --package-root receives
05_Graphical_Abstract and 06_Figures. --qa-dir receives the raw source manifest and estimates.
Dependencies: numpy, pandas, scipy, matplotlib, fonttools; local baseline.py, embed_svg_fonts.py.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import norm, chi2
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
from matplotlib.lines import Line2D
import baseline
from baseline import Dataset, logistic, std
from embed_svg_fonts import embed

INK='#203540'; TEAL='#217375'; ORANGE='#AB522C'; BLUE='#366F96'
MID='#536974'; PALE='#D3DFE2'; GRID='#DAE2E3'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.7,'axes.labelsize':8.5,
 'axes.titlesize':10.1,'xtick.labelsize':8.1,'ytick.labelsize':8.3,'legend.fontsize':8.3,
 'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'gsti-uc-submission',
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,
 'xtick.major.width':.65,'ytick.major.width':.65,'text.color':INK,'axes.labelcolor':INK,
 'xtick.color':INK,'ytick.color':INK,'axes.edgecolor':'#84969A','savefig.facecolor':'white'})
ROOT=Path(__file__).resolve().parents[1]

def calculate(root):
    sources={}
    def track(f):
        sources[str(f.relative_to(root))]=sha256(f.read_bytes()).hexdigest()
        return f
    def read(f,**kw):
        return pd.read_csv(track(f),**kw)

    inp=root/'inputs'
    res=root/'results'
    baseline.INPUT=inp/'clinical'
    for f in ['candidate_gene_expression.csv.gz','candidate_z_expression.csv.gz','clinical_score_samples.csv','frozen_205_gene_groups.csv']:
        track(baseline.INPUT/f)
    data=Dataset()
    cs=inp/'chemical'
    tiers=read(cs/'annotation_tier_membership.csv').set_index('record_id')
    all_edges=read(cs/'all_tier_edges.csv').query('stage=="All annotations"')
    base=data.g.index.to_numpy()
    strict_rows=all_edges[all_edges.record_id.map(tiers.tier_4)]
    qid=tiers[tiers.tier_4 & tiers.annotation_name.str.casefold().eq('quercetin')].index
    mol=strict_rows[strict_rows.record_id.isin(qid)].compound.unique()
    assert len(mol)==1
    qonly=data.strict & ~np.isin(base,strict_rows.loc[strict_rows.compound!=mol[0],'gene'])
    anchor=np.isin(base,['EGFR','PTPN2'])
    schemes={'original':(data.strict,~data.strict),'LOCO_A':(data.strict&~qonly,(~data.strict)|qonly),
             'LOCO_B':(data.strict&~qonly,~data.strict),'anchors_removed':(data.strict&~anchor,(~data.strict)&~anchor)}
    obs=[]
    for name,(g1,g2) in schemes.items():
        fits=[logistic(data.design(data.score(m)),data.y)[0][-1] for m in [g1,g2]]
        bs=read(res/(name+'_paired.csv.gz'))
        assert len(bs)==bs.draw.nunique()==5000 and np.allclose(bs.strict_beta-bs.remainder_beta,bs.delta)
        lo,hi=bs.delta.quantile([.025,.975])
        obs.append({'scheme':name,'sizes':[int(g1.sum()),int(g2.sum())],'delta':fits[0]-fits[1],
                    'lo':lo,'hi':hi,'draws':len(bs)})
    observed=obs[0]['delta']
    scores=[data.score(m) for m in schemes['original']]
    sample=np.column_stack([a[data.mask] for a in scores])
    X=np.column_stack([data.cov,std((scores[0]+scores[1])/2)[data.mask],std(scores[0]-scores[1])[data.mask]])
    beta,cov,ll=logistic(X,data.y); _,_,ll0=logistic(X[:,:-1],data.y)
    def vif(X,j):
        x=X[:,j]
        rest=np.delete(X,j,axis=1)
        e=x-rest@np.linalg.lstsq(rest,x,rcond=None)[0]
        return (x-x.mean())@(x-x.mean())/(e@e)
    joint=[]
    for j in [-2,-1]:
        lo,hi=np.exp(beta[j]+np.array([-1,1])*norm.ppf(.975)*np.sqrt(cov[j,j]))
        joint.append({'or':np.exp(beta[j]),'lo':lo,'hi':hi,'vif':vif(X,X.shape[1]+j)})
    common=read(inp/'provenance/frozen_effectmatched_common_scores.csv').set_index('gsm').loc[data.p.index[data.mask]]
    v205=vif(np.column_stack([data.cov,common.common,common.score]),5)
    gendir=inp/'previous_gene_reference'
    gen=read(gendir/'matched_reference_coefficients.csv')
    memberships=read(gendir/'reference_memberships.csv')
    block=read(res/'compound_block_draws.csv.gz')
    assert set(gen.draw)==set(memberships.draw)==set(block.draw)==set(range(1,2001))
    memberships=memberships.set_index('draw').loc[gen.draw]
    edges={k:set(gr.gene) for k,gr in all_edges.groupby('compound')}
    distributions=[]
    for records,masks in [(gen,(np.isin(base,genes.split(';')) for genes in memberships.genes84)),
            (block,(np.isin(base,list(set.union(*(edges[c] for c in pool.split(';'))))) for pool in block.compounds))]:
        deltas=[]
        for mask in masks:
            b1,b2=[logistic(data.design(data.score(m)),data.y)[0][-1] for m in [mask,~mask]]
            deltas.append(b1-b2)
        ds=np.array(deltas)
        assert np.max(np.abs(ds-records.delta))<1e-7
        distributions.append(ds)
    refs=[dict(lo=np.quantile(v,.025),hi=np.quantile(v,.975),rank=100*np.mean(v<observed),n=len(v)) for v in distributions]
    figs=inp/'figures/network_and_clinical'
    retained=read(figs/'directionality/metadata_activities_after_source_quarantine.csv')
    targeted=read(figs/'directionality/figure_semantics/input_curated_42_snapshot.csv')
    quarantine=targeted[targeted.evidence_status.str.startswith('quarantined')].activity_id
    assert retained.activity_id.is_unique and set(quarantine)=={12654647,12654648,25535626} and not set(quarantine)&set(retained.activity_id)
    network=figs/'target_specificity'
    null=read(network/'chembl_matched_draws_quarantine.csv')
    nodes=read(network/'chembl_candidate_membership_quarantine.csv')
    network_model=json.loads(track(network/'chembl_catalog_proximity_summary_quarantine.json').read_text())
    observed_distance=network_model['observed_distance']
    gaps=null[['full_graph','chembl_catalog']].mean()-observed_distance
    result=dict(n=len(sample),events=int(data.y.sum()),n_scale=len(data.p),r=np.corrcoef(sample.T)[0,1],
        clinical_analyses=obs,reference=refs,joint=joint,lr=2*(ll-ll0),p=chi2.sf(2*(ll-ll0),1),vif205=v205,
        layers=[int(tiers[f'tier_{i}'].sum()) for i in range(5)],retained=len(retained),quarantined=len(quarantine),
        targeted=len(targeted),mapped=int(nodes.retained.sum()),gaps=gaps.tolist(),ref_draws_network=len(null))
    tab=read(res/'sensitivity_full_precision.csv').set_index(['analysis','term','metric']).value
    for i,row in enumerate(obs):
        for col,metric in [('delta','delta'),('lo','delta_boot_lo'),('hi','delta_boot_hi')]:
            assert np.isclose(row[col],tab[row['scheme'],'contrast',metric],rtol=0,atol=1e-10)
    for j,name in zip(joint,['mean','difference']):
        for col,metric in [('or','OR'),('lo','OR_Wald_lo'),('hi','OR_Wald_hi'),('vif','VIF')]:
            assert np.isclose(j[col],tab['joint_SD550',name,metric],rtol=0,atol=1e-9)
    assert np.isclose(result['p'],tab['joint_SD550','full_vs_mean','p_LRT'],atol=1e-10)
    return result,sample,distributions,sources


def fmt(x,p):
    return f'{x:.{p}f}'.replace('-','−')

def boxfig(fig,prefix):
    for ext in ['pdf','svg']:
        path=prefix.with_suffix('.'+ext)
        fig.savefig(path,metadata={'Creator':'Matplotlib'})
        if ext=='svg':embed(path)
    plt.close(fig)

def draw7(d,xy,refs,prefix):
    fig=plt.figure(figsize=(190/25.4,208/25.4))
    def at(x,y,w,h):return fig.add_axes([x,y,w,h])
    def title(x,y,s):fig.text(x,y,s,weight='bold',size=10.3,va='top')
    title(.055,.979,'A   Scores in the same patients')
    title(.565,.979,'B   Two reference distributions')
    a=at(.111,.597,.336,.323)
    a.scatter(*xy.T,color=TEAL,alpha=.45,lw=0,s=10)
    lim=[xy.min()-.10,xy.max()+.10]
    a.plot(lim,lim,ls=':',color=MID,lw=.85)
    a.set(xlim=lim,ylim=lim,xlabel='Strict-path score (84 genes, SD)',ylabel='Remainder score (121 genes, SD)')
    a.text(.04,.95,f'{d["n"]} patients\nr = {d["r"]:.3f}',transform=a.transAxes,va='top',size=8.5)
    observed=d['clinical_analyses'][0]['delta']
    bins=np.linspace(min(v.min() for v in refs)-.005,max(v.max() for v in refs)+.005,39)
    heights=[np.histogram(v,bins)[0].max() for v in refs]
    for i,(dist,summary,label,color) in enumerate(zip(refs,d['reference'],['Matched gene partitions','Whole-compound draws'],[BLUE,TEAL])):
        y=.815 if i==0 else .616
        ax=at(.587,y,.377,.105)
        ax.hist(dist,bins=bins,color=color,alpha=.60,edgecolor='white',lw=.3)
        ax.axvline(observed,color=ORANGE,lw=1.7)
        for q in ['lo','hi']:ax.axvline(summary[q],color=INK,ls='--',lw=.8)
        ax.set_xlim(bins[0],bins[-1]); ax.set_ylim(0,max(heights)*1.08);ax.set_yticks([0,100])
        ax.set_title(label,loc='left',fontsize=8.8,weight='bold',pad=3)
        ax.set_ylabel('Draws',fontsize=8)
        if i==0:ax.tick_params(labelbottom=False)
        else:ax.set_xlabel('Coefficient difference (log odds / SD)')
        fig.text(.587,y-.012 if i==0 else .533,
                 f'95% [{fmt(summary["lo"],4)}, {fmt(summary["hi"],4)}]   ·   {summary["rank"]:g}% below',
                 va='top',fontsize=8.1)
    fig.text(.587,.489,f'Observed Δ = {fmt(observed,3)}',color=ORANGE,size=8.4,weight='bold')
    fig.add_artist(Line2D([.05,.968],[.464,.464],transform=fig.transFigure,lw=.6,color=GRID))
    title(.055,.438,'C   Sensitivity of the coefficient difference')
    title(.565,.438,'D   Joint healing model')
    labels=['Original','Reassign quercetin-only','Remove quercetin-only','Remove EGFR / PTPN2']
    ca=at(.071,.121,.392,.289)
    ca.axvline(0,color=MID,lw=.85,ls='--')
    for i,(v,label) in enumerate(zip(d['clinical_analyses'],labels)):
        y=3-i
        ca.errorbar(v['delta'],y,xerr=[[v['delta']-v['lo']],[v['hi']-v['delta']]],fmt='o',color=TEAL,ms=4.3,capsize=3)
        ca.text(-.181,y+.24,f'{label}   {v["sizes"][0]} / {v["sizes"][1]}',fontsize=8.25,va='bottom',bbox=dict(fc='white',ec='none',pad=0.2))
        ca.text(-.181,y-.135,f'{fmt(v["delta"],3)} [{fmt(v["lo"],3)}, {fmt(v["hi"],3)}]',fontsize=8.0,va='top',color=MID,bbox=dict(fc='white',ec='none',pad=0.2))
    ca.set(xlim=(-.186,.175),ylim=(-.52,3.63),yticks=[],xticks=[-.15,-.10,-.05,0,.05,.10,.15],
           xlabel='Strict minus remainder (log odds / SD)')
    ca.spines.left.set_visible(False);ca.tick_params(axis='x',labelsize=8)
    fig.text(.071,.055,'Bars: 95% paired patient-bootstrap intervals\n5,000 shared draws per analysis',fontsize=8.3,va='center',linespacing=1.45)
    da=at(.588,.162,.377,.206)
    da.axvline(1,color=MID,ls='--',lw=.85)
    for i,(v,label) in enumerate(zip(d['joint'],['Mean','Difference'])):
        y=1-i
        da.errorbar(v['or'],y,xerr=[[v['or']-v['lo']],[v['hi']-v['or']]],fmt=['o','s'][i],color=[TEAL,ORANGE][i],capsize=3,ms=4.8)
        da.text(.390,y+.39,f'{label}  ·  VIF {v["vif"]:.2f}',size=8.4,weight='bold',va='center')
        da.text(.390,y+.18,f'{v["or"]:.3f} [{v["lo"]:.3f}, {v["hi"]:.3f}]',size=8.2,va='center')
    da.set(xscale='log',xlim=(.38,1.28),ylim=(-.25,1.58),yticks=[],xlabel='Healing OR per SD (95% Wald CI)')
    da.xaxis.set_major_locator(FixedLocator([.4,.5,.7,1,1.2]))
    da.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:g}'));da.minorticks_off();da.spines.left.set_visible(False)
    fig.text(.588,.082,f'Difference added to mean: LRT P = {d["p"]:.3f}',fontsize=8.4,weight='bold')
    fig.text(.588,.043,f'205-gene score with common reference:\ncandidate VIF {d["vif205"]:.2f} (separate model)',fontsize=8.2,linespacing=1.35)
    boxfig(fig,prefix)

def draw_ga(d,prefix):
    fig=plt.figure(figsize=(180/25.4,72/25.4))
    def write(x,y,txt,size=8.6,**kw):
        return fig.text(x,y,txt,fontsize=size,va='top',**kw)
    write(.026,.963,'Does chemical traceability distinguish a healing association?',13.3,weight='bold')
    write(.027,.852,'Gleditsia sinensis thorn annotations and week-8 mucosal healing in ulcerative colitis',9.3,color=MID)
    fig.add_artist(Line2D([.026,.973],[.771,.771],transform=fig.transFigure,color=INK,lw=.8))
    X=[.027,.275,.521,.765]
    for i,(x,heading,sub) in enumerate(zip(X,['Sample & spectrum','Assay & source','Protein network','Clinical expression'],
                                     ['Workbook + GNPS','ChEMBL + source audit','STRING + ChEMBL','GSE206285 biopsies'])):
        write(x,.729,f'Layer {i+1}',8.0,color=MID)
        write(x,.652,heading,9.7,weight='bold')
        write(x,.565,sub,8.0,color=MID)
        if i:fig.add_artist(Line2D([x-.014,x-.014],[.061,.699],transform=fig.transFigure,color=GRID,lw=.75))
    # Three groups of bars use only values sharing the same denominator or units.
    # The source-review tally separates exclusions from the post-quarantine frame.
    def bar(x,y,width,col,thin=.011):
        fig.add_artist(plt.Rectangle((x,y),width,thin,transform=fig.transFigure,facecolor=col,edgecolor='none'))
    write(X[0],.466,f'{d["layers"][0]} → {d["layers"][-1]}',15.4,weight='bold',color=TEAL)
    for y,n,lbl in [(.312,d['layers'][0],'Annotations'),(.207,d['layers'][1],'With MS2'),(.102,d['layers'][-1],'Meet strict rule')]:
        write(X[0],y,f'{lbl}   {n}',8.15)
        bar(X[0],y-.070,.190*n/d['layers'][0],TEAL)
    write(X[1],.468,f'{d["retained"]:,} retained',11.6,weight='bold',color=TEAL)
    write(X[1],.340,'Activity records after\nsource exclusions',8.4,linespacing=1.15)
    n=d['targeted'];q=d['quarantined']
    write(X[1],.178,f'{q} of {n} audited: quarantined',8)
    for i in range(n):
        px=X[1]+(i%21)*.0096; py=.088-(i//21)*.024
        bar(px,py,.0066,ORANGE if i<q else PALE,.015)
    write(X[2],.470,'Distance gap (edges)',9.15,weight='bold')
    for y,gap,lbl in [(.341,d['gaps'][0],'Full graph'),(.207,d['gaps'][1],'ChEMBL directory')]:
        write(X[2],y,f'{lbl}  {gap:.3f}',8.25)
        bar(X[2],y-.083,.185*gap/.18,BLUE if lbl=='Full graph' else TEAL,.026)
    write(X[2],.071,f'{d["mapped"]} nodes · ref − obs.',8.0,color=MID)
    sizes=d['clinical_analyses'][0]['sizes']
    write(X[3],.468,f'{sizes[0]} vs {sizes[1]} genes',11.4,weight='bold',color=TEAL)
    write(X[3],.34,f'LRT P = {d["p"]:.3f}',8.55,weight='bold')
    write(X[3],.210,'No distinct healing\nsignal detected',8.75,linespacing=1.25)
    fig.savefig(prefix.parent/'Graphical_Abstract_300dpi.png',dpi=300,facecolor='white')
    boxfig(fig,prefix)

def main():
    args=ArgumentParser(description=__doc__)
    args.add_argument('--source-root',type=Path,default=ROOT)
    args.add_argument('--package-root',type=Path)
    args.add_argument('--qa-dir',type=Path)
    a=args.parse_args(); root=a.source_root.resolve()
    pack=a.package_root or root/'submission_package'; qa=a.qa_dir or root/'submission_qa'
    ga=pack/'05_Graphical_Abstract'; figs=pack/'06_Figures'
    for p in [ga,figs,qa]:p.mkdir(parents=True,exist_ok=True)
    d,xy,refs,sources=calculate(root)
    draw7(d,xy,refs,figs/'Figure_7');draw_ga(d,ga/'Graphical_Abstract')
    (qa/'figure7_ga_source_checks.json').write_text(json.dumps({'inputs_sha256':sources,'estimates':d},indent=2,ensure_ascii=False))
if __name__=='__main__':main()
