# ============================================================
# Cross-tool comparison: for each isolate, build presence/absence
# matrices of virulence factors and resistance mutations across the
# different gene-prediction tools. This is the antidote to looking
# at every prediction separately.
# ============================================================

rule compare_isolate:
    input:
        vir = lambda w: expand(f"{OUT}/virulence/{{s}}.virulence.tsv", s=isolate_samples(w.isolate)),
        res = lambda w: expand(f"{OUT}/resistance/{{s}}.resistance.tsv", s=isolate_samples(w.isolate)),
    output:
        vir_mat = f"{OUT}/compare/{{isolate}}.virulence_matrix.tsv",
        res_mat = f"{OUT}/compare/{{isolate}}.resistance_matrix.tsv",
    params:
        isolate = "{isolate}",
        outdir  = OUT,
        meta    = META,
    conda:
        "../envs/report.yaml"
    script:
        "../scripts/compare.py"
