# ============================================================
# Integration and reporting
# ============================================================

rule aggregate:
    input:
        collect_targets(),
    output:
        combined = f"{OUT}/report/summary_combined.tsv",
    params:
        outdir  = OUT,
        samples = SAMPLES,
        meta    = META,
    conda:
        "../envs/report.yaml"
    script:
        "../scripts/aggregate.py"

rule report:
    input:
        combined = f"{OUT}/report/summary_combined.tsv",
        matrices = compare_targets(),
    output:
        html = f"{OUT}/report/anotfun_report.html",
    params:
        outdir   = OUT,
        isolates = ISOLATES,
        meta     = META,
    conda:
        "../envs/report.yaml"
    script:
        "../scripts/make_report.py"
