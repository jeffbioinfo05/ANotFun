"""Normalize ChroQueTas output into a standard mutation table.
The exact output layout may vary across ChroQueTas versions, so parsing
is tolerant (columns matched by keyword). Adjust pick() if your version
differs."""
import csv
import glob
import os

sample = snakemake.params.sample
rawdir = snakemake.params.rawdir
out = snakemake.output.tsv

candidates = []
for pat in ("*summary*.tsv", "*Summary*.tsv", "*summary*.txt", "*.tsv", "*.txt"):
    candidates += glob.glob(os.path.join(rawdir, "**", pat), recursive=True)
candidates = [c for c in candidates if not c.endswith(".done")]

header = ["sample", "gene", "mutation", "drug", "resistance", "confidence", "source_file"]
rows = []


def read_table(path):
    with open(path) as fh:
        content = fh.read().strip()
    if not content:
        return []
    lines = content.splitlines()
    delim = "\t" if "\t" in lines[0] else ","
    reader = csv.DictReader(lines, delimiter=delim)
    parsed = []
    for row in reader:
        low = {(k or "").strip().lower(): (v or "").strip() for k, v in row.items()}

        def pick(*names):
            for name in names:
                for k in low:
                    if name in k:
                        return low[k]
            return ""

        parsed.append({
            "gene": pick("gene", "protein"),
            "mutation": pick("mutation", "substitution", "aa_change", "change"),
            "drug": pick("drug", "fungicide", "antifungal", "compound"),
            "resistance": pick("resistance", "phenotype", "effect"),
            "confidence": pick("confidence", "score", "evidence"),
        })
    return parsed


for c in sorted(set(candidates)):
    try:
        for r in read_table(c):
            r["source_file"] = os.path.basename(c)
            rows.append(r)
    except Exception as e:  # noqa: BLE001
        print(f"[parse_resistance] warning: could not read {c}: {e}")

with open(out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(header)
    for r in rows:
        if r["gene"] or r["mutation"]:
            w.writerow([sample, r["gene"], r["mutation"], r["drug"],
                        r["resistance"], r["confidence"], r["source_file"]])
