# Polysome-seq analysis of RTTN-mutant human brain organoids

R scripts for the polysome-seq analysis in:

> Hadar A\*, Draganova K\*, *et al.*, Götz M\*\*, Reiner O\*\*. **RTTN moonlights beyond the centrosome to control ribosome biogenesis and tRNA modification in human brain organoids.** Manuscript in preparation.

RTTN is a centrosomal protein mutated in severe malformations of cortical development. The study finds that RTTN mutations also impair ribosome biogenesis, polysome assembly and protein synthesis. These scripts ask which transcripts change their ribosome association in RTTN-mutant telencephalon organoids, and how those transcripts differ in codon usage, length and GC content.

The repository covers the polysome-seq analysis only. It does not include read alignment and counting, single-cell analysis, tRNA pseudouridine sequencing, alternative splicing, proteomics or imaging.

## Experimental design

RNA was sequenced from total lysate and three sucrose-gradient fractions, with three replicates per genotype and fraction.

| Label in the files | Meaning |
| --- | --- |
| `B` | Control |
| `g20`, `rot20` | RTTN<sup>C27Y</sup> |
| `10F` | Second RTTN-mutant line |
| `TOTAL` | Total RNA |
| `f80S` | Monosomes (80S) |
| `LP` | Light polysomes |
| `HP` | Heavy polysomes |

## Scripts

| Step | Script | Purpose | Manuscript |
| --- | --- | --- | --- |
| 1 | `DEseq_interaction.R` | Finds transcripts whose fraction association changes in the mutant | Fig. 3 |
| | `DEseq2_interaction_functions.R` | Functions used by step 1 | |
| 2 | `clean_genome_library.R` | Keeps the longest coding sequence per gene | |
| 3 | `count_usage.R` | Compares codon usage of up and down genes with all genes | Supplementary Table 1 |
| 4 | `figure_for_manuscript.R` | Draws codon usage scatter plots | |
| 5 | `plot_gene_length.R` | Compares transcript lengths | Fig. 3m,n |
| 6 | `calc_gc_content.R` | Compares GC content | |
| 7 | `calc_ribo_efficiency.R` | Calculates a ribosome-loading score per gene | |

Steps 4–7 are independent of each other. `count_usage.o.R` is an earlier version of `count_usage.R`, kept for reference.

## Requirements

R 4.1 or later. Install the packages once:

```r
install.packages(c("BiocManager", "tidyverse", "pheatmap", "ggrepel", "patchwork"))
BiocManager::install(c("DESeq2", "biomaRt", "Biostrings"))
```

Step 1 needs an internet connection, because it gets gene types from Ensembl through biomaRt. Results can change slightly between Ensembl releases.

## Input files

Input data are not included in this repository. Place the files in the repository root, unless a folder is given.

| File | Used in step | Format |
| --- | --- | --- |
| `countsMatrix_rot20_no40S.txt` | 1 | Raw counts, with a `Gene` column and one column per sample |
| `conditions_no40S_rot20.txt` | 1 | One row per sample, in the same order as the count columns, with `genotype` (`B`, `g20`), `fraction` (`TOTAL`, `f80S`, `LP`, `HP`) and `luciferase` (spike-in signal) |
| `all_human_caninical_nuc.fasta.txt` | 2 | Human canonical coding sequences, with headers in the form `>ENSG...\|SYMBOL` |
| `gene_length.txt` | 5 | Columns `gene`, `UTR5_len`, `utr3_len`, `CDS_len` |
| `results1_10F/`, `results2_rot20/` | 3, 5–7 | Folders for the differential expression tables from step 1 |

## Running the analysis

Run everything from the repository root. Input files and options are set at the top of each script. Steps 3–6 show plots on screen without saving them, so run those in RStudio or another interactive R session.

### 1. Differential fraction association

```bash
Rscript DEseq_interaction.R
```

The model is `~ genotype + fraction + genotype:fraction`. The interaction terms test whether the mutation changes a transcript's abundance in a fraction relative to total RNA. An "up" gene therefore gained association with that fraction in the mutant, beyond any change in total RNA.

- Only protein-coding genes with more than 20 reads across all samples are tested.
- Size factors come from the luciferase spike-in. Set `norm_method` to `'cpm'` for library-size scaling, or to `'deseq2'` for the DESeq2 default.
- Genes pass at adjusted p ≤ 0.05, |log2 fold change| ≥ 1 and baseMean ≥ 10.

The main output is `DEresults_reference_no40_rot20_21jan26.csv`, with counts and all contrasts. Move it to `results2_rot20/` for the later steps. The script also writes filtered tables, transformed counts, mean counts and two heatmaps.

For the 10F line, change the input and output file names and set `genotypes` to match the labels in your metadata file.

### 2. One coding sequence per gene

Set `inputlib_nuc` to `all_human_caninical_nuc.fasta.txt`, then run:

```bash
Rscript clean_genome_library.R
```

As saved, the script uses `all_human_caninical_nuc_uniq.fasta` as both input and output, so it needs this change the first time.

### 3. Codon usage

`count_usage.R` counts in-frame codons in the up genes, the down genes and all genes, leaving out stop codons and ambiguous codons. For each codon it reports:

- the log2 ratio of its frequency in the gene set to its frequency in all genes
- a two-sided Fisher's exact test, with Benjamini–Hochberg correction
- a significance flag for adjusted p < 0.05 and |log2 ratio| > 0.584 (about 1.5-fold)

Before running:

- **Input table:** the script reads `results1_10F/DE_results.csv`, a reduced table with gene symbols in the first column and only the contrast columns after it. Step 1 does not create this file.
- **Contrast:** set `i` and `j` to the pass and direction columns: 6 and 7 for 80S, 12 and 13 for LP, 18 and 19 for HP.
- **Gene selection:** as saved, the "special selection" block keeps only genes that change in 80S and not in LP or HP. Skip that block to use all genes from the chosen contrast.
- **Output:** results go to `temp.csv`. Change `output` for each contrast so that files are not overwritten.

Supplementary Table 1 uses a stricter cutoff of |log2 ratio| > 1 (2-fold).

### 4. Codon usage plots

`figure_for_manuscript.R` reads `rot20_plotFigure_LP.csv`, which holds the columns `codon`, `count_all`, `fraction_all`, `count_down`, `fraction_down`, `count_up` and `fraction_up` from step 3. It creates two plots. `p2` highlights a chosen list of codons, and `p2.1` highlights outliers from a linear regression. Print either one to see it:

```r
source("figure_for_manuscript.R")
print(p2)
```

### 5. Transcript length

`plot_gene_length.R` compares total transcript length (5′ UTR + coding sequence + 3′ UTR) between all genes, up genes and down genes, using violin plots and two-sided Wilcoxon rank-sum tests. Each panel selects its own genes (80S, LP and HP), and columns are found by name. The number of genes and the p-values are printed for each panel. To switch between the rot20 and 10F lines, change `input_file` and `line_name` at the top. Set `what_to_plot` to `CDS_len`, `UTR5_len` or `utr3_len` to compare one part of the transcript.

### 6. GC content

`calc_gc_content.R` makes the same comparison for the GC content of coding sequences, and also prints the median of each group. Set `i` and `j` first (see [Column positions](#column-positions)).

### 7. Ribosome loading

```bash
Rscript calc_ribo_efficiency.R
```

Mean normalized counts, plus 1, are combined into one score per gene and genotype:

```text
RiboLoad = (1 × 80S + 3 × LP + 10 × HP) / Total
```

The output, `RiboLoad_20_14Apr26.csv`, has the control score (`load_b`), the mutant score (`load_mut`) and the contrast columns.

## Column positions

Steps 3, 6 and 7 select columns by number, and the numbers depend on the layout of the table. The positions for step 3 are given in that section; those for steps 6 and 7 are below. **Check them before each run**, for example with `names(de)`.

| Table layout | 80S pass, direction | LP | HP |
| --- | --- | --- | --- |
| Written by step 1 (first column is a row number) | 63, 64 | 70, 71 | 77, 78 |
| Rearranged rot20 table (first column is `Gene`) | 60, 61 | 66, 67 | 72, 73 |

- `calc_ribo_efficiency.R` is set up for the rearranged rot20 table. The replicate columns for the step 1 layout are listed in its comments under `10f`. The contrast columns copied by `de[,56:91]` must be changed too.
- `calc_gc_content.R` selects genes only once, so all three panels show the same genes despite their 80S, LP and HP titles. To compare fractions, set `i` and `j` and select the genes again before each panel.

## Data availability

Sequencing data: *accession number to be added.*

## Citation

If you use this code, please cite the manuscript above. The full reference will be added on publication.

## License and contact

This code is distributed under the MIT License. See the
[LICENSE](LICENSE) file for details.
