# ANotFun

*ANalysis of the Fungal pathogenome*

**Integrated investigation of virulence and antifungal resistance in clinical fungal pathogens, starting from predicted proteomes — and comparing multiple gene-prediction tools side by side.**

ANotFun is a [Snakemake](https://snakemake.github.io/) pipeline that takes
predicted proteomes (amino-acid FASTA) of fungal genomes and, for each one,
investigates:

- **Virulence** — by *homology* against **PHI-base** and **DFVF**
- **Antifungal resistance** — by known *point mutations*, via **ChroQueTas + FungAMR**
  (e.g. Cyp51A/ERG11 for azoles, FKS1 for echinocandins)
- **Quality** — proteome statistics and completeness (BUSCO, protein mode)
- **Functional context** (optional) — CAZymes via dbCAN

When you have **several predictions of the same genome from different tools**,
ANotFun does the thing that is otherwise a nightmare to do by hand: it **compares
them**. For each isolate it builds presence/absence matrices showing which
virulence factors and resistance mutations each tool recovers, so tool-specific
artefacts and robust findings become obvious at a glance.

> **Key concept:** virulence and resistance are detected differently. Virulence is
> the *presence* of a gene homologous to a known factor. Resistance is usually
> **not** gene presence/absence but a *specific mutation* in a target gene — which
> is why the resistance module uses ChroQueTas/FungAMR instead of a plain BLAST.

---

## Pipeline overview

```
predicted proteomes (aa FASTA), N tools per isolate
      │
      ├─ QC ............... statistics + BUSCO (protein mode)
      ├─ Virulence ....... DIAMOND blastp vs PHI-base + DFVF
      ├─ Resistance ...... ChroQueTas (FungAMR) → point mutations
      └─ Functional (opt.) dbCAN (CAZymes)
                 │
                 ├─ Cross-tool comparison (per isolate) → agreement matrices
                 └─ Integration → summary_combined.tsv + HTML report
```

## Repository layout

```
anotfun/
├── config/
│   ├── config.yaml         # parameters and database paths
│   └── samples.tsv         # sample sheet (edit this)
├── workflow/
│   ├── Snakefile
│   ├── rules/              # qc, virulence, resistance, functional, compare, report
│   ├── scripts/            # parsers, comparison and report generation
│   └── envs/               # per-tool conda environments
├── resources/db/           # downloaded databases (PHI-base, DFVF) — not versioned
├── data/proteomes/         # your input proteomes — not versioned
├── docs/databases.md       # where to get each database
└── environment.yml         # base environment (Snakemake)
```

## Installation

```bash
# 1. clone
git clone https://github.com/<your-user>/anotfun.git
cd anotfun

# 2. base environment (Snakemake). Requires conda/mamba.
conda env create -f environment.yml
conda activate anotfun

# 3. ChroQueTas (resistance module): install per
#    https://github.com/nmquijada/ChroQueTas and make sure ChroQueTas.sh is on PATH
```

DIAMOND, BUSCO and dbCAN are installed automatically by Snakemake with `--use-conda`.

## Prepare the databases

See `docs/databases.md`. In short:

- Download the **PHI-base** protein FASTA → `resources/db/phibase.faa`
- Download the **DFVF** protein FASTA → `resources/db/dfvf.faa`
- **FungAMR** is downloaded automatically by ChroQueTas

Check with:

```bash
python workflow/scripts/prepare_databases.py --config config/config.yaml
```

## Prepare the samples

Put proteomes in `data/proteomes/` and list them in `config/samples.tsv`. Each row
is **one prediction**; rows that share an `isolate` are treated as different tools
predicting the **same genome** and are compared against each other.

| column | description |
|---|---|
| `sample` | unique id for this prediction (e.g. `B8441_funannotate`) |
| `isolate` | genome/strain id shared by predictions to be compared |
| `predictor` | prediction tool (e.g. `funannotate`, `braker3`, `helixer`) |
| `proteome` | path to the protein FASTA |
| `species` | species name (must match `ChroQueTas.sh --list_species`) |
| `busco_lineage` | BUSCO lineage (optional; falls back to the default) |

Example:

```
sample              isolate  predictor    proteome                             species            busco_lineage
B8441_funannotate   B8441    funannotate  data/proteomes/B8441_funannotate.faa Candida auris      saccharomycetes_odb10
B8441_braker3       B8441    braker3      data/proteomes/B8441_braker3.faa     Candida auris      saccharomycetes_odb10
B8441_helixer       B8441    helixer      data/proteomes/B8441_helixer.faa     Candida auris      saccharomycetes_odb10
```

## Run

```bash
# check the logic without running anything (dry-run)
snakemake -n --cores 8

# full run with conda environments
snakemake --use-conda --cores 8
```

Outputs in `results/`:

- `results/virulence/<sample>.virulence.tsv` — candidate virulence factors
- `results/resistance/<sample>.resistance.tsv` — resistance mutations
- `results/compare/<isolate>.virulence_matrix.tsv` — virulence agreement across tools
- `results/compare/<isolate>.resistance_matrix.tsv` — resistance agreement across tools
- `results/report/summary_combined.tsv` — combined table (isolate × predictor)
- `results/report/anotfun_report.html` — **final report** (summary + comparison matrices)

## Key parameters (`config/config.yaml`)

- `virulence.min_pident`, `virulence.min_qcov`, `virulence.evalue` — BLAST stringency
- `qc.run_busco` — toggle BUSCO
- `functional.run_dbcan` — toggle CAZyme annotation
- `threads` — cores per rule

## Limitations and good practice

- All findings are **computational candidates** and require validation.
- Resistance coverage depends on the species/genes present in FungAMR/ChroQueTas —
  not every clinical species is covered.
- Secretion/effectors and secondary-metabolite clusters (antiSMASH) would require
  the nucleotide genome, not just the proteome.

## Databases and tools

- **PHI-base** — Pathogen–Host Interactions Database (v5.0, 2025)
- **DFVF** — Lu, Yao & Zhang, *Database*, 2012
- **FungAMR** — Bédard et al., *Nature Microbiology*, 2025
- **ChroQueTas** — Quijada et al. (github.com/nmquijada/ChroQueTas)
- **DIAMOND**, **BUSCO**, **dbCAN**, **Snakemake**

## License

MIT — see `LICENSE`.
