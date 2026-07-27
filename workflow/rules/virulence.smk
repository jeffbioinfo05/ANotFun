# ============================================================
# Virulence: protein homology against PHI-base and DFVF
# ============================================================

rule diamond_makedb:
    input:
        faa = lambda w: config["databases"][w.db],
    output:
        dmnd = f"{OUT}/db/{{db}}.dmnd",
    params:
        prefix = f"{OUT}/db/{{db}}",
    conda:
        "../envs/diamond.yaml"
    shell:
        "diamond makedb --in {input.faa} -d {params.prefix} --quiet"

rule diamond_blastp:
    input:
        query = sp_proteome,
        dmnd  = f"{OUT}/db/{{db}}.dmnd",
    output:
        raw = f"{OUT}/virulence/raw/{{sample}}.{{db}}.tsv",
    params:
        evalue = config["virulence"]["evalue"],
        qcov   = config["virulence"]["min_qcov"],
        mts    = config["virulence"]["max_target_seqs"],
    threads: config["threads"]
    conda:
        "../envs/diamond.yaml"
    shell:
        r"""
        diamond blastp -q {input.query} -d {input.dmnd} -o {output.raw} \
            --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp scovhsp stitle \
            -e {params.evalue} --query-cover {params.qcov} --max-target-seqs {params.mts} \
            -p {threads} --quiet
        """

rule parse_virulence:
    input:
        phibase = f"{OUT}/virulence/raw/{{sample}}.phibase.tsv",
        dfvf    = f"{OUT}/virulence/raw/{{sample}}.dfvf.tsv",
    output:
        tsv = f"{OUT}/virulence/{{sample}}.virulence.tsv",
    params:
        sample     = "{sample}",
        min_pident = config["virulence"]["min_pident"],
    conda:
        "../envs/report.yaml"
    script:
        "../scripts/parse_virulence.py"
