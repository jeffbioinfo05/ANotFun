"""Consolidate virulence hits (DIAMOND) against PHI-base and DFVF.
Keeps the best hit (highest bitscore) per protein/database."""
import csv
import os

COLS = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore",
        "qcovhsp", "scovhsp", "stitle"]

min_pident = float(snakemake.params.min_pident)
sample = snakemake.params.sample


def load(path, db):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            d = dict(zip(COLS, line.split("\t")))
            try:
                if float(d["pident"]) < min_pident:
                    continue
            except ValueError:
                continue
            d["db"] = db
            rows.append(d)
    return rows


rows = load(snakemake.input.phibase, "PHI-base") + load(snakemake.input.dfvf, "DFVF")

best = {}
for r in rows:
    key = (r["qseqid"], r["db"])
    if key not in best or float(r["bitscore"]) > float(best[key]["bitscore"]):
        best[key] = r

out_cols = ["sample", "db", "query", "hit_id", "pident", "qcov", "evalue", "bitscore", "description"]
with open(snakemake.output.tsv, "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(out_cols)
    for r in sorted(best.values(), key=lambda x: (x["db"], -float(x["bitscore"]))):
        w.writerow([sample, r["db"], r["qseqid"], r["sseqid"], r["pident"],
                    r.get("qcovhsp", ""), r["evalue"], r["bitscore"], r.get("stitle", "")])
