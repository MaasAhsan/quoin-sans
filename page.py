import base64,json,unicodedata
from fontTools.ttLib import TTFont
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from fontTools.pens.boundsPen import BoundsPen
W='fonts/web/QuoinSans-Variable.woff2'
f=TTFont('fonts/otf/QuoinSans-Bold.otf')
ch=[chr(u) for u in sorted(f.getBestCmap()) if unicodedata.category(chr(u)) not in('Zs','Cf','Cc')]
ch=[x for x in ch if x.isascii() and x.isalpha()]+[x for x in ch if x.isascii() and not x.isalpha()]+[x for x in ch if not x.isascii()]
s=open('page.src.html').read().replace('@@FONT@@',base64.b64encode(open(W,'rb').read()).decode()).replace('@@CHARS@@','Array.from('+json.dumps(''.join(ch),ensure_ascii=False).replace('<','\\u003c')+')')
open('specimen.html','w').write(s); print(len(s)//1024,'KB',len(ch))
