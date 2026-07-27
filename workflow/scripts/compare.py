"""Cross-tool comparison for a single isolate.

Builds presence/absence matrices where rows are features (virulence
factors or resistance mutations) and columns are the gene-prediction
tools (predictors). This shows, at a glance, which findings are
recovered by every tool and which are tool-specific."""
import csv
import os

OUT = snakemake.params.outdir
isolate = snakemake.params.isolate
meta = snakemake.params.meta  # dict: sample -> {isolate, predictor, species}

samples = [s for s, m in meta.items() if m["isolate"] == isolate]
predictors = [meta[s]["predictor"] for s in samples]


def read_tsv(path):
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_matrix(path, feature_cols, rows_by_key, desc_by_key=None):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        extra = ["description"] if desc_by_key is not None else []
        w.writerow(feature_cols + extra + predictors + ["n_predictors", "n_total"])
        for key in sorted(rows_by_key):
            feats = list(key)
            cells = [rows_by_key[key].get(p, "") for p in predictors]
            n = sum(1 for p in predictors if rows_by_key[key].get(p))
            d = [desc_by_key.get(key, "")] if desc_by_key is not None else []
            w.writerow(feats + d + cells + [n, len(predictors)])


# ---- virulence: feature = (db, hit_id) ----
vir_rows, vir_desc = {}, {}
for s in samples:
    pred = meta[s]["predictor"]
    for r in read_tsv(os.path.join(OUT, "virulence", f"{s}.virulence.tsv")):
        key = (r.get("db", ""), r.get("hit_id", ""))
        vir_rows.setdefault(key, {})[pred] = r.get("pident", "") or "yes"
        vir_desc[key] = r.get("description", "")
write_matrix(snakemake.output.vir_mat, ["db", "hit_id"], vir_rows, vir_desc)

# ---- resistance: feature = (gene, mutation, drug) ----
res_rows = {}
for s in samples:
    pred = meta[s]["predictor"]
    for r in read_tsv(os.path.join(OUT, "resistance", f"{s}.resistance.tsv")):
        key = (r.get("gene", ""), r.get("mutation", ""), r.get("drug", ""))
        res_rows.setdefault(key, {})[pred] = r.get("confidence", "") or "yes"
write_matrix(snakemake.output.res_mat, ["gene", "mutation", "drug"], res_rows)
