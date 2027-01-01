"""Build the figure from summary.csv, without a plotting dependency."""
from pathlib import Path
import math
import csv

root = Path(__file__).resolve().parent
with (root/'summary.csv').open() as f:
    results = {(r['dataset'],r['model'],int(r['size'])):float(r['delta_pp'])
               for r in csv.DictReader(f) if r['batch']=='both' and r['rule']=='spread'}
parts = ['''<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="560" viewBox="0 0 1040 560" role="img" aria-labelledby="t d">
<title id="t">Length coverage versus random sampling</title>
<desc id="d">Each bar gives the change in mean accuracy in percentage points for the same number of training examples per species. The panels share a scale.</desc>
<rect width="1040" height="560" fill="#f9faf7" rx="18"/>
<g font-family="DejaVu Sans, sans-serif" fill="#1a3143">''']
def text(x,y,s,size=17,color='#19394a',anchor='start',weight=400):
    parts.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{color}" text-anchor="{anchor}">{s}</text>')
def rect(x,y,w,h,c):
    parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="3" fill="{c}"/>')
def line(x,y,u,v,c):
    parts.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{c}"/>')
text(42,41,'PLANT SAMPLING    /    400 PAIRED SPLITS    /    01 JAN 2027',15,'#526b70',weight=700)
text(40,85,'Does covering the length range improve accuracy?',31,weight=700)
text(42,123,'Change from random selection at the same training size, in percentage points',20)
teal,blue='#067364','#34519c'
for x,name,col in [(738,'LDA',teal),(849,'5NN',blue)]:
    rect(x,153,20,20,col)
    text(x+29,169,name,18,col,weight=700)
hi=max(1,math.ceil(max(results.values())+.15))
lo=min(0,math.floor(min(v for k,v in results.items() if k[0]!='Shape')))
def y(v): return 442-210*(v-lo)/(hi-lo)
for j,ds in enumerate(['Flavia','Iris']):
    left=79+500*j
    text(left,194,ds+'  /  '+('leaf images' if not j else 'flowers'),22,weight=700)
    for v in range(lo,hi+1):
        line(left,y(v),left+410,y(v),'#a0b2ae' if v==0 else '#d4e0dc')
        text(left-12,y(v)+6,str(v),16,'#455969','end')
    for i,m in enumerate([5,10,15,19]):
        cx=left+51+102*i
        for model,color,dx in [('LDA',teal,-23),('5NN',blue,23)]:
            val=results[ds,model,m]
            top=min(y(0),y(val))
            rect(cx+dx-17,top,34,abs(y(val)-y(0)),color)
            text(cx+dx,y(val)+(-8 if val>=0 else 19),f'{val:.2f}',15,color,'middle',700)
        text(cx,478,str(m),19,'#19394a','middle',700)
text(520,521,'Training examples per species',20,'#19394a','middle',700)
parts.append('</g></svg>')
(root/'coverage.svg').write_text('\n'.join(parts)+'\n')
