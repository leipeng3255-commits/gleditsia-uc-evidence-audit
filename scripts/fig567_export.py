"""Shared vector export for clinical panels. Embeds SIL/BiTstream licensed DejaVu font subsets in SVG."""
from pathlib import Path
from io import BytesIO
import base64, hashlib, json
import xml.etree.ElementTree as ET
from fontTools import subset
from fontTools.ttLib import TTFont
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'figures'
RESULTS = ROOT/'results'
DATA = ROOT/'inputs/figures'
CLINICAL = DATA/'network_and_clinical/clinical_context/after_quarantine'
DIAGNOSTIC = DATA/'audit_extensions/clinical_model_diagnostics'
PARTITIONS = ROOT/'inputs/previous_gene_reference'
assert json.loads((RESULTS/'phase0_gate.json').read_text())['pass_gate']
assert (RESULTS/'sensitivity_84_vs_121_summary.csv').is_file()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.7,
    'axes.labelsize':8.7,'axes.titlesize':9.1,'xtick.labelsize':8.4,
    'ytick.labelsize':8.4,'legend.fontsize':8.3,'pdf.fonttype':42,
    'ps.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,
    'axes.spines.right':False,'axes.linewidth':.7,'xtick.major.width':.65,
    'ytick.major.width':.65, 'axes.labelcolor':'#23343C','text.color':'#23343C'})
def save(fig, number, inputs, measurements):
    name=f'Figure_{number}'
    for ext in ['pdf','svg']:
        fig.savefig(OUT/f'{name}.{ext}',facecolor='white',metadata={'Creator':'Matplotlib'})
    f=OUT/f'{name}.svg'
    xml=ET.fromstring(f.read_bytes())
    nodes=xml.findall('.//{http://www.w3.org/2000/svg}text')
    assert nodes
    text=''.join(''.join(n.itertext()) for n in nodes)
    css=[]
    for weight in ['normal','bold']:
        path=font_manager.findfont(font_manager.FontProperties(family='DejaVu Sans',weight=weight))
        ft=TTFont(path); opt=subset.Options();opt.name_IDs=['*']
        sub=subset.Subsetter(options=opt);sub.populate(text=text);sub.subset(ft)
        ft.flavor='woff'
        stream=BytesIO();ft.save(stream)
        blob=base64.b64encode(stream.getvalue()).decode()
        css.append(f"@font-face {{font-family:'DejaVu Sans';font-style:normal;font-weight:{weight};src:url(data:font/woff;base64,{blob}) format('woff');}}")
    svg=f.read_text()
    assert '<defs>' in svg
    f.write_text(svg.replace('<defs>','<defs><style type="text/css">'+''.join(css)+'</style>',1))
    plt.close(fig)
    sha=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
    (RESULTS/f'fig567_{number}_checks.json').write_text(json.dumps(
        {'source_sha256':{str(x.relative_to(ROOT)):sha(x) for x in inputs},'measurements':measurements,
         'embedded_svg_fonts':2,'editable_svg_text_nodes':len(nodes),
         'outputs':{ext:sha(OUT/f'{name}.{ext}') for ext in ['pdf','svg']}},
        ensure_ascii=False,indent=2,default=lambda x:x.item()))
