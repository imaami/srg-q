import re,fitz,io,os
from reportlab.pdfgen import canvas
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics
from reportlab.lib.colors import HexColor
for name,fn in [('reg','DejaVuSans'), ('bold','DejaVuSans-Bold'), ('mono','DejaVuSansMono')]:
    pdfmetrics.registerFont(TTFont(name, '/usr/share/fonts/truetype/dejavu/'+fn+'.ttf'))
src=fitz.open("main.pdf")
W,H=src[0].rect.width,src[0].rect.height
L=67.8
ink='#142E44'; sea='#007974'; dim='#436176'; line='#CCDDE0'
buf=io.BytesIO()
c=canvas.Canvas(buf,pagesize=(W,H))
def put(x,y,text,font='reg',size=10,color=ink,right=False):
    c.setFillColor(HexColor(color));c.setFont(font,size)
    (c.drawRightString if right else c.drawString)(x,H-y,text)
def hr(y,color=line):
    c.setStrokeColor(HexColor(color)); c.setLineWidth(.55); c.line(L,H-y,W-L,H-y)
def marks(pg,top=True):
    if top:
        put(L,39,'CYCLIC WINDOWS', 'bold',8,sea)
        put(W-L,39,'GRAPH THEORY     /     RESEARCH NOTES', 'mono',8,dim,True)
        hr(49)
    hr(H-48)
    put(L,H-31,'Cyclic search    /    1.3', 'reg',8,dim)
    put(W-L,H-31,f'{pg:02d}   /   {len(src)+1:02d}', 'mono',8,dim,True)
starts=[]
for i,p in enumerate(src):
    for block in p.get_text('dict')['blocks']:
        for row in block.get('lines',[]):
            for s in row['spans']:
                if s['size']>15 and s['text'].strip() == str(len(starts)+1) and s['bbox'][0] < L+2: starts.append((i+2,row['bbox'][1]))
print('section markers',starts)
assert len(starts)==19
starts.insert(0,(2,60))
put(L,62,'RESEARCH NOTES     /     DISCRETE MATHEMATICS', 'bold',9,sea)
put(L,110,'The algebra of', 'bold',30)
put(L,146,'cyclic windows', 'bold',30)
for i in range(16):
    for j in range(16):
        c.setFillColor(HexColor(sea if i&j==j else '#E1EFEE'))
        c.rect(W-L-(16-j)*6.15,H-54-(i+1)*6.15,5.1,5.1,stroke=0,fill=1)
put(L,178,'From de Bruijn sequences to strongly regular graphs', 'reg',12.4)
put(L,206,'Project origin and supervision', 'bold',9,sea)
put(L+178,206,'Juuso Alasuutari', 'reg',10.2)
put(L,224,'All mathematical work', 'bold',9,sea)
put(L+178,224,'ChatGPT (OpenAI)', 'reg',10.2)
c.setFillColor(HexColor('#EDF6F4')); c.roundRect(L,H-302,W-2*L,60,6,stroke=0,fill=1)
put(L+14,263,'INFINITE FAMILIES      /      SECTIONS 16–18', 'bold',8.5,sea)
put(L+14,285,'Two changes can rule out directed arrows and preserve every edge.', 'reg',10.7)
put(L,325,'CONTENTS', 'bold',9,sea)
put(W-L,325,'PAGE','bold',8,dim,True)
labels=['How the question arose and who contributed','Exact support, integer counts and weighted paths','Four classes and a universal construction','Complete linear identities and a two-lap obstruction','The unique affine cut and its Pascal basis','Minimum covers and the classification through 64 vertices','XOR symmetry and a 256-vertex witness','The random graph threshold and limiting law','What a change of numbering can buy','Single-edge deletions and the affine hull','A cut that loses arrows but covers every edge','Nonlinear cuts from Pascal switches','Independent changes and the two central switches','Exact closure without visiting every position','How many Pascal words can be omitted?','Necessary conditions for complete bipartite targets','An infinite family containing the order-13 example','Four changes at orders of the form 3p + 1','An explicit family at power-of-two orders','Reproduction and remaining questions']
for k,((p,y),title) in enumerate(zip(starts,labels)):
    yy=349+22.1*k
    hr(yy-13.8)
    put(L,yy,'%02d'%k if k else '•','mono',10,sea)
    put(L+35,yy,title,'bold' if k==16 else 'reg',9.7)
    put(W-L,yy,'%02d'%p,'mono',10,dim,True)
marks(1,False); c.showPage()
for i in range(len(src)):
    marks(i+2); c.showPage()
c.save()
decor=fitz.open(stream=buf.getvalue(),filetype='pdf')
out=fitz.open()
out.insert_pdf(decor,from_page=0,to_page=0)
out.insert_pdf(src)
for i in range(1,len(out)):
    page=out[i]; page.show_pdf_page(page.rect,decor,i)
for k,(p,y) in enumerate(starts):
    out[0].insert_link({'kind':fitz.LINK_GOTO,'from':fitz.Rect(L,336+k*22.1,W-L,355+k*22.1),'page':p-1,'to':fitz.Point(0,max(0,y-18))})
out.set_toc([[1,t,p] for (p,y),t in zip(starts,labels)])
out.set_metadata({'title':'The algebra of cyclic windows','author':'ChatGPT (OpenAI)','subject':'Whole-word overlays and strongly regular graphs'})
out.save('cyclic-window-algebra-1.3.pdf',garbage=4,deflate=True)
