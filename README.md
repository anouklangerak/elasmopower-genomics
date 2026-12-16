# elasmopower-genomics

Custom scripts used in:

> Langerak A, Megens H-J, Winter HV, Greenway E, Nijland R, Hermans A (2027). *Endangered, but not (yet) in their genes: comparative population genomics of tope and spurdog in the North Sea and English Channel.* [journal, DOI when available]

Whole-genome resequencing data (20 tope, *Galeorhinus galeus*; 20 spurdog, *Squalus acanthias*) are available from the European Nucleotide Archive under study accessions **PRJEB131771** (tope) and **PRJEB131772** (spurdog).

Standard tools (BWA-MEM, SAMtools, GATK, BCFtools, PLINK, IBDseq, GONE, PSMC) were run with the settings given in the Methods of the paper. This repository contains the custom scripts referred to in the Methods.

Dataset A refers to Gg:A or Sa:A
Dataset B refers to Gg:B or Sa:B
Dataset C refers to Gg:C or Sa:C

## Scripts

| Script | Methods section | What it does |
|---|---|---|
| `scripts/callable_mask.sh` | Genetic diversity | Builds a BED file of callable sites: read depth (mosdepth) between 5 and the per-individual share of the site-level maximum depth, in at least 10 of 20 individuals, on the retained chromosomes only. |
| `scripts/diversity_stats.py` | Genetic diversity | Nucleotide diversity (π), Watterson's θ<sub>W</sub>, Tajima's D, H<sub>o</sub>, H<sub>e</sub>, singleton-excluded estimators and the folded SFS, per callable bp, genome-wide, per chromosome and in 100 kb / 10 kb windows; per-individual heterozygosity and F. |
| `scripts/filter_roh.py` | Runs of homozygosity | Removes ROH of which < 50% is callable, or ≥ 20% lies in windows with excess population heterozygosity (population median > 2× the genome median; flagged windows ≤ 5 windows apart are joined and extended by 2 windows on each side). |
| `scripts/ibd_mantel.py` | Relatedness and population structure | Mantel test (Pearson r; two-sided, 10,000 permutations, fixed seed) between genetic distance (PLINK 1 − IBS) and great-circle distance; optional exclusion of individuals for sensitivity analysis. |

## Order of use

```
callable_mask.sh  →  diversity_stats.py  →  filter_roh.py
(PLINK --distance square 1-ibs)  →  ibd_mantel.py
```

`filter_roh.py` uses the per-individual 100 kb window table written by `diversity_stats.py`.

## Expected folder structure

All scripts take the species name (`tope_hap1` or `spurdog`) as first argument and work relative to a project root (`$ELASMO_ROOT`, default: the current directory):

```
<ROOT>/<species>/
├── <species>_chr_lengths.txt                      chromosome  length
├── sample_coords.txt                              sample  lat  lon
├── bam/<sample>_rh.bam                            final BAMs
├── filtering_v2/<species>_snps_HWE.vcf.gz         filtered SNPs (dataset A)
├── isolation_by_distance_v2/<species>_gendist.mdist(.id)   PLINK 1-IBS matrix
├── diversity_v2/                                  written by callable_mask.sh / diversity_stats.py
└── roh_v2/                                        bcftools roh output; written by filter_roh.py
```

## Examples

```bash
export ELASMO_ROOT=/path/to/project
sbatch callable_mask.sh spurdog
python3 diversity_stats.py spurdog
python3 filter_roh.py spurdog --method bcftools --file spurdog_bcftools_roh_G20.txt
python3 ibd_mantel.py tope_hap1 --exclude Gg22
```

## Requirements

- Python ≥ 3.8 with numpy, pandas, matplotlib
- BCFtools 1.23, mosdepth 0.3.13, BEDTools, HTSlib (bgzip, tabix)
- PLINK 1.9 (for the distance matrix used by `ibd_mantel.py`)

See `environment.yml` for the conda environment used.

## License

MIT, see `LICENSE`.

## Contact

Anouk Langerak, Wageningen University & Research — anouk.langerak@wur.nl
