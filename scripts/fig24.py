"""Generate Figures 2 and 4 from frozen sources. Figure 2 summarizes spectral agreement.
Figure 4 compares candidate distances across diseases and backgrounds.
Run with the interpreter that has requirements_plot.txt installed."""
from pathlib import Path
import base64,hashlib,json,io
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import findfont,FontProperties
from fontTools.ttLib import TTFont
from fontTools import subset

ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'inputs/figures'
OUT=ROOT/'figures'
REC=ROOT/'results'
assert json.loads((REC/'phase0_gate.json').read_text())['pass_gate']
assert (REC/'sensitivity_84_vs_121_summary.csv').is_file()
G=R/'gnps_comparisons'
D=R/'network_and_clinical/target_specificity'
C=R/'audit_extensions/chemical_support_propagation'
LOG={}
inputs=[]
def df(p):
    inputs.append(p)
    return pd.read_csv(p)
def jdata(p):
    inputs.append(p)
    return json.loads(p.read_text())
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.titlesize':9.5,
    'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8.5,'legend.fontsize':8,
    'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'gleditsia-revision-v1',
    'axes.spines.top':False,'axes.spines.right':False})
def svg_embed(p):
    s=p.read_text()
    root=ET.fromstring(s)
    chars=''.join(''.join(e.itertext()) for e in root.iter('{http://www.w3.org/2000/svg}text'))
    css=[]
    for weight in ('normal','bold'):
        font=TTFont(findfont(FontProperties(family='DejaVu Sans',weight=weight)))
        if 'FFTM' in font: del font['FFTM']
        sub=subset.Subsetter();sub.populate(text=chars);sub.subset(font)
        font.flavor='woff'
        data=io.BytesIO();font.save(data)
        encoded=base64.b64encode(data.getvalue()).decode('ascii')
        css.append(f"@font-face{{font-family:'DejaVu Sans';font-weight:{weight};src:url(data:font/woff;base64,{encoded}) format('woff');}}")
    s=s.replace('<defs>','<defs><style type="text/css">'+''.join(css)+'</style>',1)
    p.write_text(s)
    assert s.count('data:font/woff;base64,')==2 and len(list(root.iter('{http://www.w3.org/2000/svg}text')))>15
def export(fig,num):
    name=f'Figure_{num}'
    for ext in ['pdf','svg']:
        fig.savefig(OUT/f'{name}.{ext}',facecolor='white')
    svg_embed(OUT/f'{name}.svg')
    fig.savefig(REC/f'fig24_preview_{num}.png',dpi=145,facecolor='white')
    plt.close(fig)
def figure2():
    tiers=df(C/'annotation_tier_membership.csv')
    countsA=[int(tiers[f'tier_{i}'].sum()) for i in range(5)]
    scores=df(G/'nearest_scan_reference_competition.csv')
    sel=scores[scores.record_id.isin(['M0508','M0436'])].sort_values(['record_id','file'],ascending=[False,False],kind='stable')
    m=df(G/'rdkit_reference_metadata.csv')
    counts=[int(m.metadata_key_status.eq(k).sum()) for k in ['full_key_equal','connectivity_equal_full_key_differs','both_unavailable']]
    assert countsA==[930,477,241,36,34] and counts==[563,68,4] and sum(counts)==len(m)==635
    assert len(sel)==6 and sel.record_id.value_counts().tolist()==[3,3]
    S=[dict(record=str(r.record_id),file=Path(r.file).stem,matched=r.full_key_equal_best_score,alternate=r.connectivity_differs_best_score) for r in sel.itertuples()]
    LOG['fig2']={'availability':countsA,'panelB':S,'panelC':counts,'unique_reference_records':len(m)}
    fig=plt.figure(figsize=(190/25.4,215/25.4))
    a=fig.add_axes([.31,.73,.62,.22]);b=fig.add_axes([.31,.34,.62,.28]);c=fig.add_axes([.31,.065,.62,.13])
    def title(ax,letter,s):
        ax.text(-.46,1.08,letter,transform=ax.transAxes,fontsize=11,fontweight='bold')
        ax.set_title(s,loc='left',pad=13,fontweight='bold')
    colors=['#A8B5BF','#8AA9AF','#6C9C9F','#20878A','#086E72']
    y=np.arange(5)[::-1];a.hlines(y,0,countsA,color=colors,lw=7)
    for yy,vv in zip(y,countsA):a.text(vv+22,yy,str(vv),va='center')
    a.set(xlim=(0,1060),ylim=(-.5,4.5),yticks=y,yticklabels=['Workbook entries','Eligible MS2 scan','Scorable library match','Full key + single adduct','Plus SMILES/key agreement'],xticks=[0,250,500,750,1000],xlabel='Workbook annotation records')
    title(a,'A','Evidence filters are not confirmations')
    y=np.arange(6)[::-1]
    b.hlines(y,sel.full_key_equal_best_score,sel.connectivity_differs_best_score,color='#A9B6BF',lw=1.2)
    b.scatter(sel.full_key_equal_best_score,y,s=25,c='#087E82',marker='o',label='Recorded full key matches',zorder=3)
    b.scatter(sel.connectivity_differs_best_score,y,s=26,c='#C95525',marker='D',label='Different connectivity key',zorder=3)
    b.set(xlim=(0,1),ylim=(-.6,5.6),xticks=np.arange(0,1.01,.2),yticks=y,yticklabels=[f'{r.record_id}  {Path(r.file).stem}' for r in sel.itertuples()],xlabel='Square-root weighted cosine')
    b.grid(axis='x',color='#e4e8eb',lw=.5,ls=':');b.set_axisbelow(True)
    b.legend(loc='upper left',bbox_to_anchor=(0,-.21),ncol=2,frameon=False,handletextpad=.5,columnspacing=1.3)
    title(b,'B','Same query scan, competing references')
    y=np.arange(3)[::-1];c.hlines(y,0,counts,color=['#087E82','#C95525','#88959F'],lw=7)
    for yy,vv in zip(y,counts):
        c.annotate(f'n = {vv}' if yy==0 else str(vv),xy=(vv,yy),xytext=(7,0),textcoords='offset points',ha='left',va='center',fontweight='bold' if yy==0 else 'normal')
    c.set(xlim=(0,650),ylim=(-.5,2.5),xticks=[0,200,400,600],yticks=y,yticklabels=['Full keys agree','Connectivity only','Both unavailable'],xlabel='Unique library–spectrum records')
    title(c,'C','SMILES-derived versus recorded key')
    for ax in (a,b,c):
        ax.tick_params(axis='y',length=0,pad=8);ax.spines['left'].set_visible(False)
    export(fig,2)
def figure4():
    summary=df(D/'after_quarantine/disease_module_results.csv').set_index('disease')
    refs=df(D/'after_quarantine/disease_module_reference_draws.csv').pivot(index='draw',columns='disease',values='distance')
    paired=df(D/'after_quarantine/paired_disease_contrasts.csv')
    catalog=jdata(D/'chembl_catalog_proximity_summary_quarantine.json')
    catdraw=df(D/'chembl_matched_draws_quarantine.csv')
    membership=df(D/'chembl_candidate_membership_quarantine.csv')
    canonical=['Crohn disease','asthma','type 2 diabetes mellitus','rheumatoid arthritis']
    byname={name.casefold():ident for ident,name in summary['name'].items()}
    paired=paired.set_index('reference_disease').loc[[byname[n.casefold()] for n in canonical]].reset_index()
    uc='MONDO_0005101'; nodes=int(summary.loc[uc,'candidate_nodes']);retained=int(membership.retained.sum())
    assert len(refs)==len(catdraw)==5000 and nodes==membership.eligible.sum()==293 and retained==285 and len(membership)==294
    assert nodes-retained==catalog['candidate_dropped_for_exact_degree_pool']==8 and catalog['candidate_excluded_not_in_strict_catalog']==0
    color,orange,ink,gray='#367A91','#B34D22','#1B2B34','#A8B1B6'
    fig=plt.figure(figsize=(190/25.4,156/25.4))
    grid=fig.add_gridspec(2,2,height_ratios=[1.3,1],left=.18,right=.965,bottom=.18,top=.92,hspace=1.05,wspace=.99)
    def title(ax,letter,s):
        ax.text(-.11,1.11,letter,transform=ax.transAxes,fontweight='bold',fontsize=11,va='bottom')
        ax.set_title(s,loc='left',pad=10,fontweight='bold')
    a=fig.add_subplot(grid[0,0])
    a.hist(refs[uc],bins=30,color=color,alpha=.85)
    obs=float(summary.loc[uc,'observed']);a.axvline(obs,color=orange,lw=1.7)
    a.set(xlabel='Mean distance to UC module (edges)',ylabel='Degree-matched sets')
    title(a,'A',f'{nodes} candidate nodes')
    a.set_ylim(0,a.get_ylim()[1]*1.18);a.text(.28,.95,'5,000 reference sets',transform=a.transAxes,va='top',fontsize=8)
    b=fig.add_subplot(grid[0,1]); measured=[]
    for i,row in enumerate(paired.itertuples()):
        diff=refs[uc]-refs[row.reference_disease]
        lo,med,hi=np.quantile(diff,[.025,.5,.975])
        assert np.allclose([lo,med,hi],[row.null_2p5,row.null_median,row.null_97p5])
        delta=float(summary.loc[uc,'observed']-summary.loc[row.reference_disease,'observed'])
        assert abs(delta-row.observed_UC_minus_other)<1e-10
        measured.append(dict(disease=summary.loc[row.reference_disease,'name'],observed=delta,q=[lo,med,hi]))
        yy=3-i;b.plot([lo,hi],[yy,yy],color=color,lw=3);b.plot(med,yy,'|',color=ink,ms=8);b.scatter(delta,yy,marker='D',color=orange,s=22,zorder=4)
    assert len(measured)==4
    b.set_yticks([3,2,1,0],['Crohn disease','Asthma','Type 2 diabetes','Rheumatoid arthritis']);b.axvline(0,color=gray,lw=.8,ls=':');b.set_xlabel('UC minus comparison distance');title(b,'B','Disease contrasts')
    c=fig.add_subplot(grid[1,:]);qs={}
    for yy,key,dkey in [(1,'full_graph','full_graph_reference'),(0,'chembl_catalog','chembl_directory_reference')]:
        q=np.quantile(catdraw[key],[.025,.5,.975]);assert np.allclose(q,catalog[dkey]['quantiles']);qs[key]=q.tolist()
        c.plot([q[0],q[2]],[yy,yy],color=color,lw=4)
        c.plot(q[1],yy,'|',color=ink,ms=10);c.scatter(catalog['observed_distance'],yy,marker='D',color=orange,s=30,zorder=4)
    c.set_ylim(-.6,1.6);c.set_yticks([1,0],['Full graph','ChEMBL directory']);c.set_xlabel('Mean distance to UC module (edges)')
    c.axvline(catalog['observed_distance'],color=orange,ls=':',lw=.9)
    title(c,'C',f'Same {retained} candidates (−{nodes-retained} ineligible nodes vs. A/B)')
    fig.text(.10,.04,'Blue: reference 2.5th–97.5th percentiles; tick: median. Orange: candidate set.\nThese intervals describe node-set selection, not patients or treatment effects.',fontsize=8)
    LOG['fig4']={'AB_nodes':nodes,'C_nodes':retained,'excluded_exact_degree_shortage':nodes-retained,'UC_distance':obs,'UC_reference_mean':refs[uc].mean(),'C_observed':catalog['observed_distance'],'C_reference_percentiles':qs,'B_paired_contrasts':measured}
    export(fig,4)
if __name__=='__main__':
    figure2();figure4()
    LOG['input_SHA256']={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    LOG['versions']={'matplotlib':mpl.__version__,'numpy':np.__version__,'pandas':pd.__version__}
    (REC/'fig24_data_checks.json').write_text(json.dumps(LOG,indent=2,ensure_ascii=False))
