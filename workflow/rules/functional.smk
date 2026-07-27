# ============================================================
# Optional functional annotation: CAZymes via dbCAN
# (enable with functional.run_dbcan: true in the config)
# ============================================================

rule dbcan:
    input:
        faa = sp_proteome,
    output:
        overview = f"{OUT}/functional/dbcan/{{sample}}/overview.tsv",
    params:
        outdir = f"{OUT}/functional/dbcan/{{sample}}",
    threads: config["threads"]
    conda:
        "../envs/dbcan.yaml"
    shell:
        r"""
        run_dbcan {input.faa} protein --out_dir {params.outdir} || \
        run_dbcan {input.faa} protein --out_dir {params.outdir} --dia_cpu {threads} || true
        if [ -f {params.outdir}/overview.txt ]; then
            cp {params.outdir}/overview.txt {output.overview}
        fi
        test -f {output.overview} || touch {output.overview}
        """
