# Retrospective numerical audit, not the original p-value calculation.
# Compare the first three stored scores with the next three in row order.
# This is not a recommendation for biological pairing.
from pathlib import Path
import pandas as pd
from scipy.stats import ttest_rel
paths = sorted((Path(__file__).parent / "reference").glob("*_Ssgsea_enrichment_scores_ES.csv"))
if not paths:
	raise FileNotFoundError("No reference result CSVs found in reference/")
for path in paths:
	df = pd.read_csv(path)
	for i in range(1, 5):
		names = df[f"Name.{i}"].iloc[:6].tolist()
		scores = pd.to_numeric(df[f"ES.{i}"].iloc[:6]).tolist()
		term = df[f"Term.{i}"].iloc[0]
		recorded = float(df[f"ES.{i}"].iloc[7])
		calculated = ttest_rel(scores[:3], scores[3:], alternative="two-sided").pvalue
		print(path.name, term, "stored:", recorded, "recalculated:", calculated)
		print("row-order pairs:", list(zip(names[:3], names[3:])))
