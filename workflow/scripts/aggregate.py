"""Aggregate per-sample results into one combined summary table,
annotated with isolate and predictor so predictions are comparable."""
import csv
import os
import re

OUT = snakemake.params.outdir
SAMPLES = list(snakemake.params.samples)
META = snakemake.params.meta


def read_tsv(path):
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def busco_complete(sample):
    p = os.path.join(OUT, "qc", "busco", sample, "short_summary.txt")
    if not os.path.exists(p):
        return ""
    m = re.search(r"C:([0-9.]+)%", open(p).read())
    return m.group(1) if m else ""


def count_data_lines(path):
    if not os.path.exists(path):
        return ""
    with open(path) as fh:
        return max(0, sum(1 for _ in fh) - 1)


rows = []
for s in SAMPLES:
    stat = (read_tsv(os.path.join(OUT, "qc", f"{s}.stats.tsv")) or [{}])[0]
    vir = read_tsv(os.path.join(OUT, "virulence", f"{s}.virulence.tsv"))
    res = read_tsv(os.path.join(OUT, "resistance", f"{s}.resistance.tsv"))
    m = META.get(s, {})
    rows.append({
        "sample": s,
        "isolate": m.get("isolate", ""),
        "predictor": m.get("predictor", ""),
        "n_proteins": stat.get("n_proteins", ""),
        "mean_len": stat.get("mean_len", ""),
        "pct_complete_models": stat.get("pct_complete_models", ""),
        "busco_complete_pct": busco_complete(s),
        "virulence_hits_total": len(vir),
        "virulence_PHIbase": sum(1 for r in vir if r.get("db") == "PHI-base"),
        "virulence_DFVF": sum(1 for r in vir if r.get("db") == "DFVF"),
        "resistance_mutations": len(res),
        "cazymes": count_data_lines(os.path.join(OUT, "functional", "dbcan", s, "overview.tsv")),
    })

cols = ["sample", "isolate", "predictor", "n_proteins", "mean_len", "pct_complete_models",
        "busco_complete_pct", "virulence_hits_total", "virulence_PHIbase", "virulence_DFVF",
        "resistance_mutations", "cazymes"]
os.makedirs(os.path.dirname(snakemake.output.combined), exist_ok=True)
with open(snakemake.output.combined, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for r in sorted(rows, key=lambda x: (x["isolate"], x["predictor"])):
        w.writerow(r)
