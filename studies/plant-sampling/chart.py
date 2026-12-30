from pathlib import Path
import csv
r = list(csv.DictReader(open("results/class_effects.csv")))
rows = [next(i for i in r if i["dataset"]=="Flavia" and i["model"]=="LDA" and i["rule"]==key) for key in ("short","long","mostly_short","mostly_long","spread")]
svg = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 910 368" width="910" height="368" role="img" aria-labelledby="label detail">
<title id="label">How many species lost at least ten percentage points of recall?</title>
<desc id="detail">Flavia LDA versus random sampling. Each of 32 squares represents one species. Short only 14, long only 10, mostly short 5, mostly long 0, and spread 0. Counts are sorted separately in each row.</desc>
<rect width="910" height="368" fill="#102d36" rx="18"/>
<g font-family="Liberation Sans, Arial, sans-serif">
<text x="34" y="41" font-size="18" font-weight="bold" letter-spacing="2" fill="#7ce4ce">FLAVIA   /   32 SPECIES   /   LDA</text>
<text x="34" y="82" font-size="29" font-weight="bold" fill="#f3fafb">Which sampling rules led to large losses?</text>
<text x="34" y="115" font-size="20" fill="#d1e1e6">Gold marks a drop of at least 10 percentage points in recall vs random sampling.</text>"""
for j,(label,row) in enumerate(zip(['Short only','Long only','Mostly short','Mostly long','Full range'],rows)):
 n=int(row['loss_10pp_or_more'])
 y=145+37*j
 svg+=f'<text x="34" y="{y+16}" font-size="21" fill="#ecf8f9">{label}</text>'
 for i in range(32):
  fill='#ffc07a' if i<n else '#41606a'
  svg+=f'<rect x="{202+i*18}" y="{y}" width="14" height="19" rx="2" fill="{fill}"/>'
 svg+=f'<text x="874" y="{y+16}" text-anchor="end" font-size="21" font-weight="bold" fill="#f3fafb">{n} / 32</text>\n'
svg+='<text x="34" y="348" font-size="17" fill="#b8ced6">Each row counts species separately. A zero can still include smaller losses.</text></g></svg>\n'
Path("recall-loss.svg").write_text(svg)

