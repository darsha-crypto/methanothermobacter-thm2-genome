# Complete genome of the methanogen *Methanothermobacter* sp. THM-2 and pangenome of the *M. marburgensis* clade

Code, intermediate tables and figures for the Scientific Data Data Descriptor

> Prabhaharan, D., Kim, H., Jeon, B. S. & Sang, B.-I. Complete genome of the methanogen *Methanothermobacter*
> sp. THM-2 and pangenome of the *Methanothermobacter marburgensis* clade. *Scientific Data* (submitted, 2026).

*Methanothermobacter* sp. strain THM-2 is a thermophilic hydrogenotrophic methanogen isolated from an
anaerobic reactor equipped with a bioelectrochemical system. Its genome was sequenced on a PacBio RS II and
assembled with HGAP (SMRT Portal v2.3) into a single circular chromosome. This repository holds the scripts
that turn the KBase outputs into the tables and figures of the paper, and documents the KBase steps
(`docs/kbase_workflow.md`).

## Data

| Data | Where |
|---|---|
| Raw PacBio RS II subreads | NCBI SRA, study SRP303417 (run SRR13558089), BioProject PRJNA562804, BioSample SAMN12650992 |
| Genome assembly | GenBank CP043480.1, assembly GCA_009917665.1 |
| Annotations, protein domains, DRAM, HMMER screens, QC reports, pangenome tables, ANI, species tree | Figshare, https://doi.org/10.6084/m9.figshare.35166082 (public on publication) |
| KBase Narratives | workspace 187207 (reads, assembly, Prokka, QC, six-genome pangenome) and 194524 (RASTtk genomes) |

## Genome at a glance

| | THM-2 |
|---|---|
| Assembly | 1 circular contig, 1,697,935 bp, GC 48.75% |
| Raw subreads (SRR13558089) | 150,803 subreads, 1,536,257,130 bases (~905×), read N50 14,997 bp |
| CheckM v1.0.18 (p__Euryarchaeota, 188 markers) | 100% complete, 0.25% contamination |
| BUSCO v5.8.3, genome mode (methanobacteria_odb10, 782 markers) | C 95.4% (S 95.1%, D 0.3%), F 2.6%, M 2.0% |
| BUSCO v5.8.3, genome mode (euryarchaeota_odb10, 234 markers) | C 97.9% (S 97.4%, D 0.4%), F 2.1%, M 0.0% |
| GTDB-Tk v2.3.2 (r214) | s__*Methanothermobacter marburgensis* (ANI 96.76%, AF 0.96; 52/53 ar53 single copy) |
| Prokka (kingdom Archaea) | 1,873 genes: 1,828 CDS, 38 tRNA, 7 rRNA |
| RASTtk (pangenome genome, 194524/101/1) | 1,743 genes |

## Technical validation (added 1 Dec 2026)

- All 150,803 SRA subreads mapped to CP043480.1 with minimap2 (mappy 2.31, map-pb): 86.8% of reads (96.3% of bases),
  mean depth 660× (SD 42×), minimum 160×, 99.99% of positions within ±50% of the mean (Fig. 8; `results/read_mapping/`).
- Flye v2.9 re-assembly of the Filtlong-filtered SRA reads (KBase 187207/530/1): the chromosome contig aligns over its
  full length with 0 substitutions and 143 single-base homopolymer indels (`results/assembly_comparison/`).
- Flye also assembled a 20,460-bp contig (GC 40.8%, 133×) that is **not in the GenBank assembly**
  (`THM-2_Flye_contig_1_20460bp_not_in_GenBank.fasta`; RASTtk: 21 CDS, mostly hypothetical, a type IIS R-M enzyme and a
  sensor histidine kinase). Its origin (plasmid/virus of THM-2 or contamination) still has to be confirmed.

## Pangenome of six genomes

OrthoMCL (KBase, object 187207/447/1) on RASTtk annotations of the six genomes in `data/genomes.tsv`
(THM-2, KEPCO-1, KEPCO-2, *M. marburgensis* Marburg and Clermont; THM-1 as outgroup): 10,371 protein-coding
genes in **2,127 gene families** — **1,326 core**, 491 accessory and 310 genome-specific; Heaps' law γ = 0.11.
THM-2: 1,743 genes, 1,608 in 1,591 homolog families, 135 singletons, 31 genome-specific families.

FastANI (mean of both directions; subset of the 12-genome matrix of the KEPCO-2 project):
KEPCO-1 96.84%, Marburg 96.70%, Clermont 96.62%, KEPCO-2 95.48%, THM-1 81.73%.

## Figures (v1.1.0)

All figures use a THM-2 colour scheme (green, brick, gold; `scripts/thm2_style.py`) and are drawn in two alternative
designs for the authors to choose from (`results/figure_options/`, overview `THM-2_figure_options.pdf`):

| Figure | Script | Option A | Option B |
|---|---|---|---|
| 1 | `13_fig1_options.py` | linear two-row genome map | circular map, CDS by COG group, cumulative GC skew |
| 2 | `14_fig2_options.py` | tree + ANI lollipops, ANI bubble grid | tree with shaded ≥95% clade, triangular ANI heat map |
| 3 | `15_fig3_options.py` | lollipop module completeness + checklist | segmented bars + checklist |
| 4 | `02_make_pangenome_figures.py` | UpSet plot | dendrogram + presence heat map + bars |
| 5 | `16_fig5_options.py` | accumulation with error bars + COG bubbles | family frequency spectrum + COG dot plot |
| 6 | `17_fig6_options.py` | pathway diagram with one dot per genome | genome × gene matrix |
| 7 | `18_fig7_options.py` | bases per length bin + cumulative, IQR ribbon | log step histogram, ECDF, heat strip |
| 8 | `19_fig8_options.py` | circular depth, histogram + box, BUSCO donuts | linear depth + marginal histogram, BUSCO bars |

BUSCO v5.8.3 (genome mode, Prodigal 2.6.3, HMMER 3.4; odb10 datasets of 2024-01-08) results are in `results/BUSCO/`.

## Repository layout

```
data/                    inputs exported from KBase (pangenome, COG hits, species tree, FastQC data, DRAM product)
docs/kbase_workflow.md   KBase apps, versions, parameters and object references
scripts/
  01_build_pangenome_tables.py   gene-family, presence/absence, Table 3 and shared-family tables
  02_make_pangenome_figures.py   Fig. 4 (rings, plus two alternative layouts) and Fig. 5 (accumulation + COG categories)
  03_fastani_matrix.py           FastANI pairwise table and ANI matrix
  04_draw_species_tree.py        Fig. 2 species tree and ANI heat map
  05_draw_genome_map.py          Fig. 1 circular genome map (pycirclize; assembly CP043480.1, Prokka GFF)
  06_draw_dram_summary.py        Fig. 3 DRAM metabolic summary
  07_methanogenesis_gene_matrix.py  methanogenesis gene copies (12-genome matrix of the KEPCO-2 project)
  08_draw_methanogenesis_genes.py   Fig. 6 (six genomes)
  09_draw_read_qc.py             Fig. 7 read length and quality distributions (FastQC of SRR13558089)
  10_draw_read_depth.py          Fig. 8 read depth along the genome
  11_map_reads_depth.py          maps the subreads (mappy/minimap2) and writes depth tables
  12_compare_assemblies.py       aligns two assemblies (minimap2 asm5) and counts substitutions/indels
  kbase/export_pangenome.js      browser snippet used to export the KBase pangenome
results/
  pangenome/   tables from script 01
  figures/     PNG (600 dpi), PDF and SVG (OptionA_circular = Fig. 4, FigS_read_QC = Fig. 7)
  ani/         ANI matrix
  methanogenesis/  gene matrix (JSON) and the six-genome table of Fig. 6 (TSV)
  Supplementary_Table_1_genomes.xlsx
```

## Reproduce

```bash
conda env create -f environment.yml && conda activate thm2-genome
python scripts/01_build_pangenome_tables.py
python scripts/02_make_pangenome_figures.py
python scripts/04_draw_species_tree.py
python scripts/08_draw_methanogenesis_genes.py
python scripts/09_draw_read_qc.py data/read_qc/raw_subreads_SRR13558089_fastqc_data.txt results/figures/FigS_read_QC
```

All figures use inward ticks, axes that end at the last tick, Arial/Liberation Sans and a width of 180 mm.

## Licence

MIT (code). The data are released under CC BY 4.0 with the Figshare record.
