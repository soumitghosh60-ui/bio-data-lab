"""Exploratory follow-up. Calculate differences from random selection by class."""
from pathlib import Path
import pandas as pd

base = Path(__file__).resolve().parent / "results"
recall = pd.read_csv(base / "recall.csv")
rows = []
for (dataset, model), block in recall.groupby(["dataset","model"]):
    for rule in ["short","long","mostly_short","mostly_long","spread"]:
        d = block[rule] - block["random"]
        rows.append([dataset,model,rule,len(d),int((d < -1e-8).sum()),
                     int((d <= -10 + 1e-8).sum()),int((d >= 10 - 1e-8).sum()),
                     d.mean(),d.median(),d.min(),d.max()])
df = pd.DataFrame(rows, columns="dataset model rule classes lower loss_10pp_or_more gain_10pp_or_more mean_pp median_pp min_pp max_pp".split())
summary = pd.read_csv(base / "summary.csv")
match = df.merge(summary, on=["dataset","model","rule"],validate="one_to_one")
assert len(match)==30 and (match.mean_pp-match.delta_pp).abs().max() < 1e-8
df.round(6).to_csv(base / "class_effects.csv", index=False)
print(df.query("model == 'LDA'").round(2).to_string(index=False))
