import pandas as pd

# ---------- samples ----------
samples_df = pd.read_csv(config["samples"], sep="\t", dtype=str).fillna("")
samples_df = samples_df.set_index("sample", drop=False)
SAMPLES = samples_df.index.tolist()

# isolates group several predictions (different tools) of the SAME genome
ISOLATES = sorted(samples_df["isolate"].unique().tolist())

# per-sample metadata passed to comparison/report scripts
META = samples_df.set_index("sample")[["isolate", "predictor", "species"]].to_dict("index")

OUT = config["outdir"].rstrip("/")

# ---------- per-sample accessors ----------
def sp_proteome(wildcards):
    return samples_df.loc[wildcards.sample, "proteome"]

def sp_species(wildcards):
    return samples_df.loc[wildcards.sample, "species"]

def sp_busco_lineage(wildcards):
    val = samples_df.loc[wildcards.sample, "busco_lineage"]
    return val if val else config["qc"]["default_lineage"]

def isolate_samples(isolate):
    return samples_df.index[samples_df["isolate"] == isolate].tolist()

# ---------- final targets (conditional on config toggles) ----------
def collect_targets():
    t  = expand(f"{OUT}/virulence/{{s}}.virulence.tsv", s=SAMPLES)
    t += expand(f"{OUT}/resistance/{{s}}.resistance.tsv", s=SAMPLES)
    t += expand(f"{OUT}/qc/{{s}}.stats.tsv", s=SAMPLES)
    if config["qc"]["run_busco"]:
        t += expand(f"{OUT}/qc/busco/{{s}}/short_summary.txt", s=SAMPLES)
    if config["functional"]["run_dbcan"]:
        t += expand(f"{OUT}/functional/dbcan/{{s}}/overview.tsv", s=SAMPLES)
    return t

def compare_targets():
    t  = expand(f"{OUT}/compare/{{iso}}.virulence_matrix.tsv", iso=ISOLATES)
    t += expand(f"{OUT}/compare/{{iso}}.resistance_matrix.tsv", iso=ISOLATES)
    return t
