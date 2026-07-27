# ---------- basic proteome statistics ----------
rule seq_stats:
    input:
        faa = sp_proteome,
    output:
        tsv = f"{OUT}/qc/{{sample}}.stats.tsv",
    params:
        sample = "{sample}",
    conda:
        "../envs/report.yaml"
    script:
        "../scripts/seq_stats.py"

# ---------- completeness via BUSCO (protein mode) ----------
rule busco_proteins:
    input:
        faa = sp_proteome,
    output:
        summary = f"{OUT}/qc/busco/{{sample}}/short_summary.txt",
    params:
        lineage = sp_busco_lineage,
        outpath = f"{OUT}/qc/busco",
        name    = "{sample}",
    threads: config["threads"]
    conda:
        "../envs/busco.yaml"
    shell:
        r"""
        busco -i {input.faa} -m proteins -l {params.lineage} \
              -o {params.name} --out_path {params.outpath} -c {threads} -f
        # normalize the short-summary name (varies by version/lineage)
        cp {params.outpath}/{params.name}/short_summary.*.txt {output.summary}
        """
