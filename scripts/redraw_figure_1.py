from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from embed_svg_fonts import embed

home=Path(__file__).resolve().parents[1]
source=home/'inputs/figures/raw_ms_full'
files=[source/'full_candidate_file_audit.csv']+[source/f'decoy_{tag}_candidate_file.csv' for tag in ('minus0p050','plus0p050','plus0p500')]
original,*decoys=[pd.read_csv(f) for f in files]
keys=['record_id','file']
assert not original.duplicated(keys).any() and original.record_id.nunique()==930
table=original.merge(decoys[1],on=keys,validate='one_to_one')
paired=table[(table.tight_scans_with_centroid>0)&(table.decoy_hit_scan_count>0)&table.tight_max_intensity.notna()&table.decoy_max_intensity.notna()]
x=np.log10(1+paired.tight_max_intensity)
y=np.log10(1+paired.decoy_max_intensity)
miss=int((table.decoy_hit_scan_count==0).sum())
values=[int((original.tight_scans_with_centroid>0).sum())]+[int(d.decoy_hit_scan_count.gt(0).sum()) for d in decoys]
nms2=original.assign(hit=original.ms2_exact_precursor_10ppm_0p2min.gt(0)).groupby('record_id').hit.sum().value_counts().reindex(range(4),fill_value=0).sort_index()
assert len(table)==len(original)==2790 and len(paired)==307 and miss==2483 and values[0]==2790
ink='#1B2B34'; blue='#367A91'; shifted='#B34D22'; gray='#829197'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.titlesize':9.1,'axes.titleweight':'bold','axes.labelsize':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':ink,'text.color':ink,'axes.titlelocation':'left','pdf.fonttype':42,'svg.fonttype':'none'})
fig,axes=plt.subplots(2,2,figsize=(190/25.4,170/25.4))
fig.subplots_adjust(left=.105,right=.975,top=.94,bottom=.165,wspace=.36,hspace=.54)
a,b,c,d=axes.flat
a.hist(original.wide_max_rt_offset_min,bins=np.linspace(-.5,.5,51),color=blue,edgecolor='white',linewidth=.4)
a.axvline(0,color=ink,lw=.7)
a.set(xlabel='Maximum centroid RT − table RT (min)',ylabel='Candidate × file records',title='A   Wide RT window (±0.5 min)')
b.bar(nms2.index,nms2,color=blue,width=.76)
b.set(xticks=range(4),xlabel='Files with a matching MS2 scan',ylabel='Candidate records',ylim=(0,nms2.max()*1.17),title='B   ±0.2 min, precursor ±10 ppm')
for i,v in nms2.items():b.annotate(str(v),(i,v),xytext=(0,4),textcoords='offset points',ha='center',va='bottom')
bars=c.bar(['Observed','−0.05 Th','+0.05 Th','+0.5 Th'],values,color=[blue,gray,gray,gray],width=.72)
c.set(ylabel='Candidate × file records',title='C   ≥1 centroid, ±0.2 min',ylim=(0,3300),yticks=[0,1000,2000,3000])
for bar,v in zip(bars,values):c.annotate(str(v),(bar.get_x()+bar.get_width()/2,v),xytext=(0,4),textcoords='offset points',ha='center',va='bottom')
d.scatter(x,y,s=6,alpha=.36,color=blue,lw=0)
lim=max(x.max(),y.max())+.2
d.plot([0,lim],[0,lim],color=shifted,lw=.8)
d.set(xlim=(0,lim),ylim=(0,lim),xlabel='Observed m/z: log10(1 + maximum intensity)',ylabel='+0.05 Th: log10(1 + maximum intensity)',title='D   Paired maxima, same RT window')
box=d.get_position()
fig.text(box.x0,.062,f'Both detected: {len(paired):,}\nShifted no hit: {miss:,} omitted',ha='left',va='center',fontsize=8.3)
for ax in axes.flat:ax.title.set_position((0,1.02))
for ext in ['pdf','svg']:
    out=home/'figures'/f'Figure_1.{ext}'
    fig.savefig(out)
    if ext=='svg':embed(out)
fig.savefig(home/'results/fig13_preview1.png',dpi=145)
(home/'results/fig13_figure1.json').write_text(json.dumps({'input_sha256':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in files},'per_annotation_MS2_file_count':nms2.to_dict(),'signal_and_offset_hits':values,'paired_detected':len(paired),'shifted_missing':miss,'panel_C_ymax':3300},indent=2))
