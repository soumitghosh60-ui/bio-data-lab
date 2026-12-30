"""Render the Flavia LDA panel from the published table with the standard library."""
from pathlib import Path
import csv
root = Path(__file__).resolve().parent
with (root/'summary.csv').open() as f:
    rows = sorted([r for r in csv.DictReader(f) if r['dataset']=='Flavia' and
                   r['model']=='LDA' and r['phase']=='pooled' and r['long_n'].isdigit()],
                  key=lambda r:int(r['long_n']))
assert len(rows)==20
svg=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 578" width="1000" height="578" role="img" aria-labelledby="title desc">
<title id="title">Averages hide errors at opposite ends of the leaf length range</title>
<desc id="desc">Flavia LDA. With only shorter examples in training, 45.83 percent of longer test leaves are correctly classified. With only longer training examples, 46.24 percent of shorter test leaves are correctly classified. The shaded range is the common screening result across both datasets and both models.</desc>
<rect width="1000" height="578" fill="#f9faf7" rx="16"/>
<g font-family="DejaVu Sans, sans-serif" fill="#152e39">''']
def text(x,y,t,size=17,c='#152e39',anchor='start',weight=400):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{c}" text-anchor="{anchor}">{t}</text>')
def line(x1,y1,x2,y2,c,w):
    svg.append(f'<line x1="{x1}" x2="{x2}" y1="{y1}" y2="{y2}" stroke="{c}" stroke-width="{w}"/>')
def x(i): return 93+i*44
def y(v): return 472-(v-40)*9
text(41,41,'FLAVIA     /     LINEAR DISCRIMINANT ANALYSIS     /     400 SPLITS',15,'#50676c',weight=700)
text(40,84,'Which test leaves does the model recognise?',32,weight=700)
curves = [('short_acc','Shorter test leaves','#007269',42),('long_acc','Longer test leaves','#b94b20',346),('accuracy','All test leaves','#263954',654)]
for key,name,col,left in curves:
    line(left,121,left+34,121,col,5)
    text(left+46,127,name,19,col,weight=700)
svg.append(f'<rect x="{x(7)-22}" y="{y(75)}" width="{44*7}" height="315" fill="#e0eee4"/>')
for v in range(40,76,5):
    line(93,y(v),929,y(v),'#ccd6d4',1)
    text(78,y(v)+6,str(v)+'%',16,'#465e67','end')
for i in range(20):
    text(x(i),498,str(i),17,'#145d40' if 7<=i<=13 else '#40555a','middle',700 if 7<=i<=13 else 400)
for key,_,col,_ in curves:
    points = ' '.join(f'{x(i)},{y(float(r[key])):.2f}' for i,r in enumerate(rows))
    svg.append(f'<polyline points="{points}" fill="none" stroke="{col}" stroke-width="3.5" stroke-linejoin="round"/>')
    for i,r in enumerate(rows):
        svg.append(f'<circle cx="{x(i)}" cy="{y(float(r[key])):.2f}" r="3.7" fill="{col}"/>')
text(533,185,'7–13 pass the study criteria',17,'#145d40','middle',700)
text(511,535,'Training examples from the longer half, out of 19 per species',20,anchor='middle',weight=700)
text(511,562,'Shading shows the common range across both models and both datasets.',16,'#50676c','middle')
svg.append('</g></svg>')
(root/'length-mix.svg').write_text('\n'.join(svg)+'\n')
