"""Rebuild the eight panels from the current source-review and graph tables."""
from pathlib import Path
import hashlib,json
import pandas as pd
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch,Rectangle
from embed_svg_fonts import embed

home=Path(__file__).resolve().parents[1]
r=home/'inputs/figures'
d=r/'activity_figures'
s=r/'network_and_clinical/directionality/figure_semantics'
paths={}
def read(path):
    paths[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
    return pd.read_csv(path)

aa,bb,cc,dd=[read(d/f'figure3{k}_data.csv') for k in 'ABCD']
audit=read(s/'input_curated_42_snapshot.csv')
frame=read(s.parent/'metadata_activities_after_source_quarantine.csv')
sample=read(r/'source_review/record_adjudication_30.csv')
q=audit.evidence_status.str.startswith('quarantined')
assert set(audit.loc[q,'activity_id'])=={12654647,12654648,25535626}
assert len(audit)==audit.activity_id.nunique()==42
assert frame.activity_id.nunique()==len(frame)==bb['count'].iloc[0]==1586
assert set(frame.activity_id).isdisjoint(audit.loc[q,'activity_id'])
pairs=frame.groupby(['molecule_chembl_id','target_uniprot_accessions']).document_chembl_id.nunique()
assert [len(pairs),frame.molecule_chembl_id.nunique(),frame.target_uniprot_accessions.nunique()]==bb['count'].tolist()[1:]
assert int((pairs==1).sum())==cc.pairs.iloc[1] and int((pairs>=2).sum())==cc.pairs.iloc[2]
# Restore the original reporter readout from each disputed source record. These
# markers retain the database target label; hatching reports source adjudication.
classes={'biophysical_binding':'Binding','coactivator_interaction_inhibition':'Cofactor','cellular_nuclear_receptor_reporter':'Reporter','cellular_pathway_reporter':'Reporter','biochemical_kinase_inhibition':'Enzyme','biochemical_phosphatase_inhibition':'Enzyme','agonist_desensitization_readout':'Desensitization','target_name_conflict_and_published_aggregation':'Reporter'}
audit['readout']=audit.semantic_class.map(classes)
assert audit.readout.notna().all() and audit.loc[q,'description_mentions_luciferase'].eq(1).all()
assert audit.loc[q,'readout'].eq('Reporter').all()
audit['quarantined']=q
audit[['activity_id','target_gene_symbols_reported','assay_chembl_id','readout','quarantined','description_mentions_luciferase']].sort_values('activity_id').to_csv(home/'results/fig13_panel_E.csv',index=False)
gpr=audit[audit.target_gene_symbols_reported.eq('GPR35')].sort_values('standard_value')
assert gpr.assay_chembl_id.nunique()==1 and gpr.document_chembl_id.nunique()==1 and len(gpr)==6
gpr=gpr.assign(uM=gpr.standard_value/1000)
assert gpr.standard_units.eq('nM').all() and gpr.standard_type.eq('IC50').all()
n_verified=int(sample.audit_status.eq('source_table_consistent').sum())
n_other=int(sample.audit_status.isin(['publisher_supporting_table_preview_consistent','author_thesis_rounded_value_consistent']).sum())
n_unresolved=len(sample)-n_other-n_verified
assert [len(sample),n_verified,n_other,n_unresolved]==[30,5,2,23]

ink='#1B2B34';blue='#367A91';gray='#A8B1B6';orange='#B34D22'
colors={'Binding':'#367A91','Cofactor':'#377F64','Reporter':'#D07A37','Enzyme':'#716397','Desensitization':'#C6A142'}
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'axes.titlesize':9.0,'axes.titleweight':'bold','axes.titlelocation':'left','axes.labelsize':8.3,'xtick.labelsize':8.3,'ytick.labelsize':8.3,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9DAAAD','axes.labelcolor':ink,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'svg.fonttype':'none','hatch.linewidth':.9})
fig=plt.figure(figsize=(190/25.4,230/25.4))
def ax(x,y,w,h):return fig.add_axes([x,y,w,h])
def title(a,letter,words):a.set_title(f'{letter}   {words}',loc='left',pad=6)
def hbars(a,labs,values,limit,colors):
    y=np.arange(len(labs))[::-1]
    a.barh(y,values,color=colors,height=.61)
    a.set_yticks(y,labs);a.set_xlim(0,limit)
    for h,v in zip(y,values):
        a.annotate(str(v),(v,h),xytext=(3,0),textcoords='offset points',va='center')
def vbars(a,labs,values,limit,colors):
    a.bar(range(len(labs)),values,color=colors,width=.60)
    a.set_xticks(range(len(labs)),labs);a.set_ylim(0,limit)
    for x,v in enumerate(values):
        a.annotate(str(v),(x,v),xytext=(0,2.5),textcoords='offset points',ha='center')
a=ax(.128,.839,.323,.112);title(a,'A','Mapping coverage')
hbars(a,['Annotations','With CID','Key mapped'],aa.published_rows.iloc[:3],1050,blue);a.set_xlabel('Workbook rows')
a=ax(.633,.839,.335,.112);title(a,'B','After quarantine')
hbars(a,['Records','Pairs','Compounds','Accessions'],bb['count'],1850,blue);a.set_xlabel('Count by entity')
a=ax(.128,.645,.323,.111);title(a,'C','Document coverage')
vbars(a,['1','≥2'],cc.pairs.iloc[1:],860,[blue,gray]);a.set_ylabel('Compound–protein pairs');a.set_xlabel('ChEMBL documents')
a=ax(.633,.645,.335,.111);title(a,'D','Evidence restrictions')
vbars(a,['All','Fragment field','≤10 μM'],dd.pairs,1050,[blue,gray,gray]);a.set_ylabel('Compound–protein pairs')
a=ax(.128,.406,.812,.155);title(a,'E',f'Targeted audit (n = {len(audit)}) vs. post-quarantine pool (n = {len(frame):,})')
genes=['CXCR1','GPR35','ITGAL','MAP3K8','PTPN2','RORC','STAT3']
for i,g in enumerate(genes):
    items=audit[audit.target_gene_symbols_reported.eq(g)].sort_values(['readout','quarantined','activity_id'])
    for j,record in enumerate(items.itertuples(),1):
        a.add_patch(Rectangle((j-.43,i-.33),.86,.66,facecolor=colors[record.readout],hatch='////' if record.quarantined else None,edgecolor=ink if record.quarantined else 'none',lw=1.1 if record.quarantined else 0))
    a.text(len(items)+.62,i,str(len(items)),va='center',ha='left')
a.set(yticks=np.arange(len(genes)),yticklabels=genes,xlim=(.45,19.9),ylim=(6.5,-.5))
a.set_xticks([]);a.tick_params(axis='y',length=0);a.spines[['left','bottom']].set_visible(False)
handles=[Patch(facecolor=c,label=lab) for lab,c in colors.items()]+[Patch(facecolor='white',edgecolor=ink,hatch='////',label='Quarantined')]
a.legend(handles=handles,loc='upper left',bbox_to_anchor=(0,-.022),ncol=6,frameon=False,columnspacing=.82,handletextpad=.28,handlelength=1.15,borderaxespad=0)
a=ax(.153,.081,.297,.222);title(a,'F','One GPR35 desensitization assay')
y=np.arange(len(gpr))[::-1];a.scatter(gpr.uM,y,color=orange,s=25,zorder=3)
a.set(xscale='log',xlim=(.06,65),xticks=[.1,1,10],xticklabels=['0.1','1','10'],yticks=y,yticklabels=gpr.candidate_name,xlabel='Desensitization IC50 (μM; log scale)')
a.grid(axis='x',alpha=.2)
for yy,v in zip(y,gpr.uM):a.annotate(f'{v:g}',(v,yy),xytext=(4,3),textcoords='offset points')
a=ax(.585,.205,.385,.098);a.axis('off');title(a,'G','Quarantined source conflicts')
a.text(0,.98,'12654647 / 12654648',weight='bold',transform=a.transAxes,va='top')
a.text(0,.77,'Quercetin: database CXCR1; source CX3CR1.',transform=a.transAxes,va='top')
a.text(0,.42,'25535626',weight='bold',transform=a.transAxes,va='top')
a.text(0,.21,'Ursolic acid: RORC value belongs to another\nsource compound.',transform=a.transAxes,va='top')
a=ax(.674,.052,.284,.095);title(a,'H',f'Source sample ({len(sample)} records)')
hbars(a,['Original table','Other support','Unresolved'],[n_verified,n_other,n_unresolved],30,[blue,'#739EAF',gray])
a.set_xlabel('Sampled activity records')
for ext in ['pdf','svg']:
    out=home/'figures'/f'Figure_3.{ext}'
    fig.savefig(out)
    if ext=='svg':embed(out)
fig.savefig(home/'results/fig13_preview3.png',dpi=145)
(home/'results/fig13_figure3.json').write_text(json.dumps({'sha256':paths,'targeted_n':len(audit),'post_quarantine_n':len(frame),'quarantined_ids':sorted(audit.loc[q,'activity_id'].tolist()),'panel_A':aa.published_rows.iloc[:3].tolist(),'panel_B':bb['count'].tolist(),'panel_C':cc.pairs.iloc[1:].tolist(),'panel_D':dd.pairs.tolist(),'panel_E_by_readout':audit.readout.value_counts().to_dict(),'panel_E_by_gene':audit.target_gene_symbols_reported.value_counts().to_dict(),'panel_F_uM':gpr.uM.tolist(),'panel_H':[n_verified,n_other,n_unresolved]},indent=2))
