# KBase workflow — *Methanothermobacter* sp. THM-2

Object references are `workspace/object/version`. Workspace 187207 (Narrative "THM-2 and Methanothermobacter
marburgensis pangenome") holds the reads, assembly, QC and the six-genome pangenome; workspace 194524 holds the
RASTtk genomes shared with the KEPCO-2 project. App versions are those of the KBase catalogue on 30 November 2026.

| Step | KBase app (module, commit) | Key parameters | Input → output object |
|---|---|---|---|
| Genome assembly (2020, outside KBase) | HGAP, SMRT Portal v2.3 (PreAssembler v2, BLASR, Quiver v1) | min. seed read 6,000 bp; 6 chunks; 24 alignment candidates; min. coverage 6 | deposited as GCA_009917665.1 (CP043480.1) |
| Import assembly | Import GenBank / NCBI | — | `187207/8/1` (MD5 identical to the polished contigs 187207/14 and /110) |
| Import reads | Import SRA File as Reads From Web, kb_uploadmethods (`5b93464`) | SRR13558089 | `187207/412/1` (150,803 subreads; 1,536,257,130 bases) |
| Read quality | FastQC v0.12.1, kb_fastqc (`7e67f70`) | — | report `187207/421/1` |
| Assembly statistics | QUAST v4.4, kb_quast (`f6be7c2`) | — | report `187207/406/1` |
| Completeness | CheckM v1.0.18, kb_Msuite (`fae9ff5`) | lineage workflow | report `187207/415/1` (100% complete, 0.25% contamination, 188 markers) |
| Taxonomy | GTDB-Tk v2.3.2, kb_gtdbtk (`99839a0`) | GTDB r214 | report `187207/420/1` (s__M. marburgensis, ANI 96.76%, AF 0.958) |
| Annotation (1) | Prokka v1.14.5, ProkkaAnnotation (`1967e07`) | `--kingdom Archaea --gcode 11` | `187207/408/1` (1,828 CDS, 38 tRNA, 7 rRNA) |
| Annotation (2) | RASTtk v1.073 | domain A | `194524/101/1` (1,743 genes; used for the pangenome) |
| Protein domains | Annotate Domains in a Genome, DomainAnnotation (`093b943e`) | `All-1.0.10`, `TIGRFAMs-15.0-only`, `NCBI-PGAP-8.0-only` | re-runs 30 Nov 2026: Prokka TIGRFAMs `187207/439/1` (578 genes, 514 models — identical to Table 2), Prokka PGAP `187207/445/1`, RASTtk `187207/451/1`, `/437/1`, `/443/1` |
| Genome set | Build GenomeSet | six genomes of `data/genomes.tsv` | `187207/433/1` |
| Pangenome | Compute Pangenome with OrthoMCL, PangenomeOrthomcl (`ec78927c`) | default | `187207/447/1` (report `/448/1`; 2,127 families, 10,371 genes) |
| Species tree | Insert Set of Genomes Into SpeciesTree v2.2.0, SpeciesTreeBuilder (`dce166f`) | 49 core COG families, nearest public genomes, FastTree2 | `187207/434/1` (report `/436/1`) |
| ANI | Compute ANI with FastANI (`5dc3c04`) | 12 genomes, KEPCO-2 project | report `194524/277/1` (six-genome subset in `results/ani/`) |
| Read filtering (validation) | Filtlong v0.2.1, kb_filtlong (`16ccf36`) | min. length 1,000 bp, keep 90%, target 500 Mb | `187207/481/1` |
| Re-assembly (validation) | Flye v2.9, kb_flye (`c0ab39e`) | pacbio-raw | `187207/530/1` (2 contigs: 1,697,925 bp and 20,460 bp); RASTtk of it `187207/565/1` |
| DRAM | Annotate and Distill Genomes with DRAM | RASTtk genome | product / annotations in `data/annotation/` |

The genome-scale metabolic model of the earlier draft (MS2 Build Prokaryotic Metabolic Models, gap-filling and FBA)
is not part of the Data Descriptor.
