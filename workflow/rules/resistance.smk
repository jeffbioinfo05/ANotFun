# ============================================================
# Antifungal resistance: point mutations via ChroQueTas + FungAMR
# ============================================================

rule chroquetas:
    input:
        faa = sp_proteome,
    output:
        done = f"{OUT}/resistance/raw/{{sample}}/.done",
    params:
        cmd     = config["resistance"]["chroquetas_cmd"],
        species = sp_species,
        outdir  = f"{OUT}/resistance/raw/{{sample}}",
        extra   = config["resistance"]["extra_args"],
    threads: config["threads"]
    conda:
        "../envs/chroquetas.yaml"
    shell:
        r"""
        rm -rf {params.outdir}
        {params.cmd} -p {input.faa} -s "{params.species}" -o {params.outdir} {params.extra} || {{
            echo "[ANotFun] Warning: ChroQueTas failed or species unavailable ({params.species})." >&2
            mkdir -p {params.outdir}
        }}
        touch {output.done}
        """

rule parse_resistance:
    input:
        done = f"{OUT}/resistance/raw/{{sample}}/.done",
    output:
        tsv = f"{OUT}/resistance/{{sample}}.resistance.tsv",
    params:
        sample = "{sample}",
        rawdir = f"{OUT}/resistance/raw/{{sample}}",
    conda:
        "../envs/report.yaml"
    script:
        "../scripts/parse_resistance.py"
