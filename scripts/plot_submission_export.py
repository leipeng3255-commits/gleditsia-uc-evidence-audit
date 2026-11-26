"""Replay approved Figures 1–6 in isolation, and make & validate publication rasters for 1–7.
Run plot_submission_evidence.py first. Use a Python with pypdfium2, pypdf, numpy, pdfplumber,
Pillow; --plot-python selects the Python with Matplotlib, pandas, scipy and fontTools. Inkscape
(optionally provided by --inkscape) independently renders the editable SVGs for visual checks.
"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image,ImageDraw
import pdfplumber
import pypdfium2 as pdfium
from pypdf import PdfReader

ROOT=Path(__file__).resolve().parents[1]
PLOT=['redraw_figure_1.py','redraw_figure_3.py','fig24.py','figure_5.py','figure_6.py']
HELPERS=['embed_svg_fonts.py','fig567_export.py']
SVG='{http://www.w3.org/2000/svg}'

def file_hash(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def render_pdf(p,scale):
    pdf=pdfium.PdfDocument(p)
    try:
        assert len(pdf)==1
        return pdf[0].render(scale=scale).to_pil().convert('RGB')
    finally:
        pdf.close()

def replay(root,pack,qa,runner):
    target=pack/'06_Figures'; target.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=qa) as name:
        tmp=Path(name);scripts=tmp/'scripts';scripts.mkdir()
        for n in PLOT+HELPERS:shutil.copy2(root/'scripts'/n,scripts/n)
        (tmp/'inputs').symlink_to(root/'inputs',target_is_directory=True)
        (tmp/'results').mkdir();(tmp/'figures').mkdir()
        for n in ['phase0_gate.json','sensitivity_84_vs_121_summary.csv']:
            shutil.copy2(root/'results'/n,tmp/'results'/n)
        def run(n):
            subprocess.run([runner,str(scripts/n)],check=True,capture_output=True,text=True)
        with ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(run,PLOT))
        logs={}
        for n in sorted((tmp/'results').glob('fig*json')):
            payload=json.loads(n.read_text())
            if 'source_sha256' in payload:
                payload['source_sha256']={k.split('/inputs/',1)[-1]:v for k,v in payload['source_sha256'].items()}
            logs[n.name]=payload
        # Compare directly to the approved files when they accompany the project.
        # Readers with a deposited tabular release alone can rebuild the vectors.
        for i in range(1,7):
            name=f'Figure_{i}'
            old=root/'figures'/(name+'.pdf')
            if old.is_file():
                p=render_pdf(tmp/'figures'/(name+'.pdf'),1.5)
                approved=render_pdf(old,1.5)
                assert p.size==approved.size and p.tobytes()==approved.tobytes(),name
            for ext in ['pdf','svg']:
                f=name+'.'+ext
                # Publish the freshly rendered vectors from this replay.
                shutil.copy2(tmp/'figures'/f,target/f)
        return logs

def audit_one(base,is_ga,qa,inkscape):
    svg=base.with_suffix('.svg'); pdf=base.with_suffix('.pdf')
    xml=ET.parse(svg)
    text=[e for e in xml.getroot().iter(SVG+'text')]
    assert len(text)>10 and not list(xml.getroot().iter(SVG+'image'))
    css=''.join(e.text or '' for e in xml.getroot().iter(SVG+'style'))
    assert css.count('data:font/woff;base64,')>=2
    view=list(map(float,xml.getroot().get('viewBox').split()))
    with pdfplumber.open(pdf) as pg:
        assert len(pg.pages)==1
        p=pg.pages[0]
        assert max(abs(p.width-view[2]),abs(p.height-view[3]))<.001
        chars=[c for c in p.chars if c['text'].strip()]
        off=[c['text'] for c in chars if min(c['x0'],c['top'],p.width-c['x1'],p.height-c['bottom']) < -.05]
        assert not off,(pdf,off)
        assert not p.images
        # Rotated PDF glyphs have width-based 'size' in pdfplumber. SVG viewBox units
        # equal PDF points here, so measure the actual specified type sizes instead.
        minsize=min(float(re.search(r'font-size: ([0-9.]+)px',e.get('style',''))[1]) for e in text)
        assert minsize>=7.99
        fonts=sorted({c['fontname'] for c in chars})
        bounds=[p.width,p.height]
    resources=PdfReader(pdf).pages[0]['/Resources'].get_object()
    for obj in resources['/Font'].get_object().values():
        font=obj.get_object()
        if '/DescendantFonts' in font:font=font['/DescendantFonts'][0].get_object()
        desc=font['/FontDescriptor'].get_object()
        assert any(k in desc for k in ['/FontFile','/FontFile2','/FontFile3'])
    tiff_dpi=600
    im=render_pdf(pdf,tiff_dpi/72)
    raster=base.with_suffix('.tiff')
    im.save(raster,dpi=(tiff_dpi,tiff_dpi),compression='tiff_lzw')
    with Image.open(raster) as data:
        actual=data.size;dpi=data.info['dpi']
        assert data.format=='TIFF' and data.mode=='RGB' and data.n_frames==1
        assert max(abs(t-tiff_dpi) for t in dpi)<.01
        expect=np.array(bounds)*tiff_dpi/72
        assert max(abs(np.array(actual)-expect))<1.1
        assert data.convert('RGB').tobytes()==im.tobytes()
        thumb=data.convert('RGB')
        thumb.thumbnail((720,900));thumb.save(qa/(base.name+'_review.png'))
    if is_ga:
        png=base.parent/'Graphical_Abstract_300dpi.png'
        with Image.open(png) as im_png:
            im_png.load()
            assert im_png.format=='PNG' and max(abs(v-300) for v in im_png.info['dpi'])<.02
            assert im_png.width>=1328 and im_png.height>=531 and abs(im_png.width/im_png.height-2.5)<.01
    independent=None
    if inkscape:
        with TemporaryDirectory(dir=qa) as w:
            op=Path(w)/'svg.png'
            subprocess.run([inkscape,str(svg),'--export-type=png','--export-width=720',
                '--export-background=white','--export-background-opacity=1','--export-filename='+str(op)],check=True,capture_output=True)
            with Image.open(op) as page:
                a=np.array(page.convert('L').resize((720,round(720*bounds[1]/bounds[0]))),float)
            b=np.array(render_pdf(pdf,1.75).convert('L').resize((a.shape[1],a.shape[0])),float)
            # Font hinting and antialiasing differ across the independent rasterizers.
            # Compare pooled ink coverage across the full plate, not individual fringe pixels.
            from PIL import ImageFilter
            def pooled(x):
                return np.asarray(Image.fromarray(x.astype('uint8')).filter(ImageFilter.GaussianBlur(radius=2)).resize((90,round(90*a.shape[0]/a.shape[1]))),float)
            corr=np.corrcoef(pooled(a).ravel(),pooled(b).ravel())[0,1]
            assert corr>.89,(svg,corr)
            independent=float(corr)
    return dict(pdf_sha256=file_hash(pdf),svg_sha256=file_hash(svg),raster_sha256=file_hash(raster),
        page_pt=bounds,min_font_pt=minsize,embedded_pdf_fonts=fonts,editable_svg_text_nodes=len(text),
        svg_pdf_pooled_ink_correlation=independent,pdf_offpage_characters=len(off),pdf_raster_images=0,
        pixel_size=actual,dpi=[float(t) for t in dpi])

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--source-root',type=Path,default=ROOT);ap.add_argument('--package-root',type=Path)
    ap.add_argument('--qa-dir',type=Path);ap.add_argument('--plot-python',default=sys.executable)
    ap.add_argument('--inkscape',default=shutil.which('inkscape'))
    args=ap.parse_args();root=args.source_root.resolve()
    pack=args.package_root or root/'submission_package';qa=args.qa_dir or root/'submission_qa'
    qa.mkdir(exist_ok=True,parents=True)
    rpt={'source_replay_figures_1_to_6':replay(root,pack,qa,args.plot_python)}
    names=[pack/'05_Graphical_Abstract/Graphical_Abstract']+[pack/'06_Figures'/f'Figure_{i}' for i in range(1,8)]
    rpt['plates']={}
    for base in names:
        rpt['plates'][base.name]=audit_one(base,base==names[0],qa,args.inkscape)
    (qa/'publication_figure_checks.json').write_text(json.dumps(rpt,ensure_ascii=False,indent=2))
    summary=Image.new('RGB',(980,math.ceil(len(names)/2)*485),'white');draw=ImageDraw.Draw(summary)
    for i,f in enumerate(names):
        im=Image.open(qa/(f.name+'_review.png'));im.thumbnail((465,449))
        x=i%2*490+10;y=i//2*485+10
        draw.text((x,y),f.name,fill='black');summary.paste(im,(x,y+18))
    summary.save(qa/'publication_figures_overview.jpg',quality=90)
    print('Validated',len(names),'plates.')
if __name__=='__main__':main()
