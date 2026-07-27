"""Generate a self-contained HTML report.

Top: per-sample summary. Then, for each isolate, cross-tool comparison
matrices for virulence factors and resistance mutations, highlighting
agreement between the different gene-prediction tools."""
import csv
import glob
import html as htmllib
import os

import pandas as pd

OUT = snakemake.params.outdir
ISOLATES = list(snakemake.params.isolates)
combined = snakemake.input.combined
html_out = snakemake.output.html

esc = htmllib.escape
df = pd.read_csv(combined, sep="\t")


def load_detail(kind):
    frames = []
    for p in sorted(glob.glob(os.path.join(OUT, kind, "*.tsv"))):
        try:
            d = pd.read_csv(p, sep="\t")
            if len(d):
                frames.append(d)
        except Exception:  # noqa: BLE001
            pass
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def df_table(d):
    if d is None or d.empty:
        return "<p class='empty'>No records found.</p>"
    return d.to_html(index=False, classes="tbl", border=0, escape=True)


def matrix_html(path, feature_cols, has_desc):
    if not os.path.exists(path):
        return "<p class='empty'>No data.</p>"
    with open(path) as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if len(rows) < 2:
        return "<p class='empty'>No features detected for this isolate.</p>"
    header = rows[0]
    n_feat = len(feature_cols) + (1 if has_desc else 0)
    pred_cols = header[n_feat:-2]
    out = ["<table class='tbl matrix'><thead><tr>"]
    for h in header[:n_feat]:
        out.append(f"<th>{esc(h)}</th>")
    for p in pred_cols:
        out.append(f"<th class='pred'>{esc(p)}</th>")
    out.append("<th>agree</th></tr></thead><tbody>")
    for r in rows[1:]:
        feats = r[:n_feat]
        preds = r[n_feat:-2]
        n, tot = int(r[-2]), int(r[-1])
        cls = "full" if n == tot else ("partial" if n > 1 else "single")
        out.append(f"<tr class='{cls}'>")
        for x in feats:
            out.append(f"<td>{esc(x)}</td>")
        for v in preds:
            if v:
                out.append(f"<td class='hit' title='{esc(v)}'>&#10003;</td>")
            else:
                out.append("<td class='miss'>&middot;</td>")
        out.append(f"<td class='agree {cls}'>{n}/{tot}</td></tr>")
    out.append("</tbody></table>")
    return "".join(out)


vir = load_detail("virulence")
res = load_detail("resistance")

compare_sections = []
for iso in ISOLATES:
    vpath = os.path.join(OUT, "compare", f"{iso}.virulence_matrix.tsv")
    rpath = os.path.join(OUT, "compare", f"{iso}.resistance_matrix.tsv")
    compare_sections.append(f"""
<h3>Isolate: {esc(iso)}</h3>
<h4>Virulence factors by tool</h4>
<div class="scroll">{matrix_html(vpath, ["db", "hit_id"], True)}</div>
<h4>Resistance mutations by tool</h4>
<div class="scroll">{matrix_html(rpath, ["gene", "mutation", "drug"], False)}</div>
""")

css = """
body{font-family:-apple-system,BlinkMacSystemFont,Segoe UI,Roboto,Helvetica,Arial,sans-serif;margin:0;background:#0f1115;color:#e6e6e6}
.wrap{max-width:1150px;margin:0 auto;padding:32px}
h1{font-size:24px;margin:0 0 2px}
.tag{color:#9aa4b2;font-size:13px;font-style:italic;margin:0 0 4px}
h2{font-size:18px;margin:34px 0 8px;border-bottom:1px solid #2a2f3a;padding-bottom:6px}
h3{font-size:15px;margin:24px 0 6px;color:#dcdfe4}
h4{font-size:13px;margin:14px 0 4px;color:#9aa4b2;text-transform:uppercase;letter-spacing:.04em}
.sub{color:#9aa4b2;font-size:13px;margin-bottom:18px}
.badge{display:inline-block;background:#1f6feb22;color:#58a6ff;border:1px solid #1f6feb55;border-radius:6px;padding:2px 8px;font-size:12px;margin-right:6px}
.legend{font-size:12px;color:#9aa4b2;margin:6px 0 0}
.legend b{color:#3fb950}
.tbl{border-collapse:collapse;width:100%;font-size:12px}
.tbl th{background:#1b2029;text-align:left;padding:6px 8px;position:sticky;top:0}
.tbl td{padding:5px 8px;border-top:1px solid #232833}
.tbl tr:hover td{background:#171b22}
.matrix th.pred{text-align:center}
.matrix td.hit{color:#3fb950;font-weight:700;text-align:center}
.matrix td.miss{color:#3a3f4a;text-align:center}
.matrix td.agree{text-align:center;font-variant-numeric:tabular-nums}
.matrix td.agree.full{color:#3fb950;font-weight:700}
.matrix td.agree.partial{color:#d29922}
.matrix tr.partial td:first-child{box-shadow:inset 3px 0 #d29922}
.matrix tr.single td:first-child{box-shadow:inset 3px 0 #6b7280}
.empty{color:#6b7280;font-style:italic}
.scroll{overflow:auto;max-height:460px;border:1px solid #232833;border-radius:8px}
footer{margin-top:40px;color:#6b7280;font-size:12px;line-height:1.5}
"""

n = len(df)
html = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ANotFun report</title><style>{css}</style></head><body><div class="wrap">
<h1>ANotFun</h1>
<p class="tag">ANalysis of the Fungal pathogenome</p>
<div class="sub">Virulence &amp; antifungal resistance &middot; {n} prediction(s) across {len(ISOLATES)} isolate(s)</div>
<div><span class="badge">PHI-base</span><span class="badge">DFVF</span><span class="badge">FungAMR / ChroQueTas</span></div>

<h2>Per-prediction summary</h2>
<div class="scroll">{df_table(df)}</div>

<h2>Cross-tool comparison</h2>
<p class="legend"><b>&#10003;</b> = feature detected by that tool &middot; the <b>agree</b> column shows how many
tools recover the feature. Rows flagged in amber are only partially shared; grey rows are tool-specific.</p>
{''.join(compare_sections)}

<h2>All virulence hits</h2>
<div class="scroll">{df_table(vir)}</div>
<h2>All resistance mutations</h2>
<div class="scroll">{df_table(res)}</div>

<footer>ANotFun &middot; Virulence detected by homology (PHI-base, DFVF); resistance by known
point mutations (FungAMR/ChroQueTas).<br>All findings are computational candidates and must be
confirmed experimentally.</footer>
</div></body></html>"""

os.makedirs(os.path.dirname(html_out), exist_ok=True)
with open(html_out, "w") as fh:
    fh.write(html)
