"""Embed subset WOFF fonts while preserving editable Matplotlib SVG text nodes."""
from base64 import b64encode
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree as ET
from fontTools import subset
from fontTools.ttLib import TTFont
from matplotlib import get_data_path

def embed(path):
    path=Path(path)
    source=path.read_text()
    root=ET.fromstring(source)
    glyphs=''.join(''.join(node.itertext()) for node in root.iter('{http://www.w3.org/2000/svg}text'))
    if not glyphs:
        raise ValueError('SVG lacks editable text')
    rules=[]
    for filename,weight in [('DejaVuSans.ttf',400),('DejaVuSans-Bold.ttf',700)]:
        font=TTFont(Path(get_data_path())/'fonts/ttf'/filename)
        options=subset.Options()
        options.drop_tables += ['FFTM']
        selector=subset.Subsetter(options=options)
        selector.populate(text=glyphs)
        selector.subset(font)
        font.flavor='woff'
        out=BytesIO()
        font.save(out)
        data=b64encode(out.getvalue()).decode()
        rules.append(f"@font-face{{font-family:'DejaVu Sans';font-style:normal;font-weight:{weight};src:url(data:font/woff;base64,{data}) format('woff')}}")
    assert '<defs>' in source and '@font-face' not in source
    path.write_text(source.replace('<defs>','<defs>\n<style type="text/css">'+''.join(rules)+'</style>',1))
