# Databases used by ANotFun

ANotFun does not redistribute third-party databases. Download each one and place
it at the expected path (or adjust the paths in `config/config.yaml`).

## Virulence (homology)

### PHI-base (Pathogen–Host Interactions)
Manually curated pathogenicity/virulence/effector genes for fungi, bacteria and
protists. Version 5.0 (2025).
- Site: http://www.phi-base.org
- Protein FASTA download: http://www.phi-base.org/download.htm
- Save as: `resources/db/phibase.faa`

### DFVF (Database of Fungal Virulence Factors)
2058 virulence factors from 228 fungal strains across 85 genera.
- Site: http://sysbio.unl.edu/DFVF/
- Download the protein set and save as: `resources/db/dfvf.faa`

## Antifungal resistance (point mutations)

### FungAMR + ChroQueTas
FungAMR (2025) holds >35,000 curated resistance-associated mutation entries across
208 drugs, 246 genes and 95 species. ChroQueTas uses FungAMR to scan the
proteome/genome for those mutations.
- ChroQueTas: https://github.com/nmquijada/ChroQueTas
- FungAMR: https://card.mcmaster.ca/fungamrhome
- Install per the repository; FungAMR is downloaded automatically.
- Make sure `ChroQueTas.sh` is on PATH (or set `resistance.chroquetas_cmd`).
- List supported species with `ChroQueTas.sh --list_species` and use exactly that
  name in the `species` column of the sample sheet.

## CAZymes (optional)

### dbCAN
Carbohydrate-active enzyme annotation. Installed via conda (`dbcan`); its databases
are downloaded by the tool on first run.

## BUSCO lineages (QC)

Choose the lineage per sample in the `busco_lineage` column. Clinical examples:
- `fungi_odb10` (generic)
- `saccharomycetes_odb10` (Candida spp., yeasts)
- `eurotiomycetes_odb10` (Aspergillus spp.)
- `tremellomycetes_odb10` (Cryptococcus spp.)
