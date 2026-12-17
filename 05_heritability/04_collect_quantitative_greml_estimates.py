#!/usr/bin/env python3
# Collect quantitative GREML estimates

import glob
import os

import pandas as pd

phen_names = open('quantitative_traits.tsv').readline().split()[2:]

hsq_files = sorted(glob.glob('pheno_cont_filt_*.hsq'), key=lambda x: int(os.path.splitext(x)[0].split('_')[-1]))

results = pd.DataFrame()
se_vals = []
if not hsq_files:
    raise FileNotFoundError("No matching GREML summaries")
for file in hsq_files:
    # The suffix is the one-based --mpheno index, even if an earlier fit is absent.
    i = int(os.path.splitext(file)[0].split("_")[-1]) - 1
    if not 0 <= i < len(phen_names) or phen_names[i] in results:
        raise ValueError(f"Unexpected phenotype index in {file}")
    with open(file) as f:
        fields = {row[0]: row[1:] for row in map(str.split, f) if len(row) >= 2}
    metrics = ["V(G)", "V(e)", "Vp", "V(G)/Vp", "logL", "logL0", "LRT", "df", "Pval", "n"]
    results[phen_names[i]] = [fields.get(name, [""])[0] for name in metrics]
    se_vals.append(fields["V(G)/Vp"][1])

results.index = metrics
results.loc['SE'] = se_vals
results.T.to_csv('heritability_quantitative.tsv', sep='\t', header=True)
