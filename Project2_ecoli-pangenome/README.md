# Open pangenome of 30 *Escherichia coli* genomes

A reproducible Snakemake workflow and analysis of 30 public *E. coli* RefSeq assemblies: species check, annotation, pangenome, core-genome phylogeny, sequence typing, resistance and virulence screening, and a test of whether the pangenome is open.

**Report:** [`report/Ecoli_pangenome_report.pdf`](report/Ecoli_pangenome_report.pdf) (all results, tables and figures).

## Key results

| | |
|---|---|
| Genomes | 30 (accessions in `config/accessions.txt`) |
| Species check | all pairwise ANI >= 96.35% (435 pairs, skani): one species |
| Gene clusters (Panaroo, strict) | 13,914 |
| Core (99-100%) / soft core (95-99%) | 3,088 / 215 |
| Shell (15-95%) / cloud (<15%) | 2,610 / 8,001 (57.5%) |
| Heaps' alpha | **0.648** (alpha < 1: open pangenome) |
| Core alignment | 3,273,897 sites; IQ-TREE 3, GTR+G, 1000 ultrafast bootstraps |
| Sequence types (Achtman MLST) | 23 STs in 30 genomes |
| Phylogroups (Clermont) | A x10, B1 x5, B2 x4, E x4, D x3, F x2, C x1, G x1 |
| Acquired resistance genes (abricate, NCBI) | none in 18 genomes; 12 genomes carry >= 1 (9 carry >= 3, max 17) |
| Virulence genes (abricate, VFDB) | 73 to 189 distinct genes per genome |

* The pangenome is open: the second genome adds ~935 new clusters, the last one still ~150.
* Midpoint rooting splits the tree into two clades with 100% support: 20 genomes (phylogroups A, B1, C, E) and 10 genomes (B2, D, F, G). The tree follows the phylogroups, and ST and phylogroup calls agree (ST131 = B2, ST11 = E, ST648 = F, ST117 = G, ST10 = A).
* Every genome has at least one resistance hit because the chromosomal AmpC gene (*blaEC*) is intrinsic; only acquired genes are counted above. The two ST131 genomes carry 4 and 13 acquired genes, so same-ST strains can differ strongly in accessory content.
* Resistance and virulence numbers are database hits, not tested phenotypes.

![Composition and accumulation](figures/pangenome_composition_accumulation.png)
![Tree and accessory genes](figures/tree_accessory_heatmap.png)
![Tree with phylogroups](figures/tree_phylogroups.png)
![ANI](figures/ani_overview.png)
![Gene frequency spectrum](figures/gene_frequency_spectrum.png)
![Heaps law fit](figures/heaps_law_fit.png)
![Gene content vs phylogeny](figures/gene_content_vs_phylogeny.png)
![Acquired resistance](figures/amr_overview.png)
![Virulence and genome size](figures/virulence_and_genome_size.png)
![Typing](figures/typing_overview.png)

## Repository layout

    run_pipeline.sh  one-command reproduction (creates env, runs Snakemake)
    environment.yml  conda env with Snakemake
    config/        config.yaml, accessions.txt
    workflow/      Snakefile, envs/*.yaml (one conda env per tool), scripts/
    data/          input genomes <accession>.fna            (not committed)
    results/
      ani/         skani table + ANI check
      prokka/      annotations                              (not committed, 1.6 GB)
      panaroo/     pangenome; small tables committed        (alignment not committed)
      tree/        IQ-TREE output; trees committed
      typing/      mlst, phylogroups, abricate tables
      summary/     key_numbers.tsv, genome_table.tsv, ...   (numbers used in the PDFs)
    figures/       final figures (PDF + PNG)
    report/        results report and task description (PDF)

## Reproduce (anyone, one command)

    git clone https://github.com/kkShrihari/Metagenomics.git
    cd Metagenomics/Project2_ecoli-pangenome
    bash run_pipeline.sh 4          # 4 cores; add "-n" after the number for a dry run

`run_pipeline.sh` creates a conda environment with Snakemake (`environment.yml`) and runs `snakemake --use-conda`. Snakemake downloads the 30 genomes listed in `config/accessions.txt` (NCBI `datasets`), builds one conda environment per tool (`workflow/envs/`) and runs every step. Needs conda or mamba ([Miniforge](https://github.com/conda-forge/miniforge)), internet access, roughly 3 GB for the results plus the conda environments, and many hours (Prokka, Panaroo and IQ-TREE dominate). Without the script: `snakemake --use-conda --cores 4` from the repository root.

Versions seen in the logs: Prokka 1.15.6, mlst 2.35.0, IQ-TREE 3.1.4, CD-HIT 4.8.1, Snakemake 7.32.4; the other tools are unpinned, so record `conda list --export` for each environment when you publish.

## Methods

1. **Species check:** `skani triangle -E`; the workflow stops if the minimum ANI is below 95%.
2. **Annotation:** Prokka (default settings, one GFF per genome).
3. **Pangenome:** Panaroo, `--clean-mode strict -a core --aligner mafft --core_threshold 0.95`.
4. **Tree:** `iqtree3 -m GTR+G -B 1000` on `core_gene_alignment.aln`.
5. **Typing:** `mlst --scheme ecoli_achtman_4` (forcing the scheme avoids a tie with the *Salmonella* scheme for `GCF_001513615.1`); phylogroups with EzClermont; `abricate --db ncbi` and `--db vfdb`.
6. **Figures and numbers:** `workflow/scripts/pangenome_figures.py`, `extra_figures.py`, `summarize.py`. Accumulation curves use 200 random genome orders (seed 1); Heaps' alpha is the negative slope of log(new genes) against log(genome number).

## Reproducibility status

* The figures, summary tables and the PDF report were generated from this layout with the scripts in `workflow/scripts/`. On a fresh clone, `snakemake -n` resolves the full workflow (71 jobs: 30 downloads, 30 Prokka runs, and the remaining steps).
* The report PDF is built separately from the summary tables (it is not a Snakemake rule); the task description is in `report/Ecoli_pangenome_tasks.pdf`.
* The tool rules (skani, Prokka, Panaroo, IQ-TREE, mlst, abricate, phylogroups, download) reproduce the commands used for these results, with flags reconstructed from the logs. They have not been rerun inside Snakemake.

## Limitations

* 30 public genomes are a convenience sample that favours clinical and outbreak clones, so they do not represent all *E. coli*.
* Repeated STs (ST11 x3; ST6131, ST10, ST648, ST131, ST7067 x2 each) over-represent some lineages.
* Gene clusters depend on annotation and the Panaroo thresholds; fragmented assemblies can inflate the cloud.
* Phylogroups and pathotypes were typed with default tools only; resistance and virulence results are database hits.
