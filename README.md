# PanAxis

[![PanAxis project DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24692376.svg)](https://doi.org/10.5281/zenodo.24692376)
[![Bioconda version](https://img.shields.io/conda/vn/bioconda/panaxis?label=Bioconda)](https://anaconda.org/bioconda/panaxis)

[简体中文](README.zh-CN.md)

**A reference-independent gene-level coordinate system for population-scale pangenomics.**

Pangenome studies can group genes from different accessions into hierarchical orthologous groups (HOGs). Comparing where those HOGs occur still calls for a shared chromosome coordinate system. Many ancestral chromosome reconstruction methods rely on a species tree and often draw on outgroups for evolutionary context. Within species, frequent hybridization and recombination can make a single bifurcating tree a poor description of population history.

PanAxis integrates original gene orders and collinearity across accessions to build a gene-level consensus axis for each homologous chromosome. It requires no designated reference genome, outgroup, or phylogenetic tree. The axes provide a common coordinate system for pangenome visualization, comparative genomics, and population genetic analyses.

The output includes a primary record for every HOG, including groups whose positions remain unresolved. Alternative locations and their support are also retained.

## Quick start

Requires Python 3.10 or newer. [PanAxis on PyPI](https://pypi.org/project/panaxis/)

```bash
pip install panaxis
```

Install from Bioconda with Conda.

```bash
conda install -c conda-forge -c bioconda panaxis=0.1.0
```

Run the bundled example from the repository root.

```bash
panaxis build --genes examples/genes.tsv --output-dir demo-results
panaxis locate demo-results/coordinates.tsv HOG_X HOG_Z
```

From the repository root, you can also install with `python -m pip install .` or run directly with `python -m panaxis`. In the example, two accessions place `HOG_X` between `HOG_A` and `HOG_B`, and a third places it between `HOG_B` and `HOG_C`. `HOG_Z` occurs on an unplaced scaffold, so its primary row has empty coordinate fields.

## Real example with 33 sorghum accessions

The [input preparation guide](examples/sorghum33/README.md) links to the original downloads and explains how to assemble a PanAxis input locally from Supplementary Data 7 and the original genome annotations. The input contains 988,756 gene occurrences assigned to 54,959 HOGs across 33 accessions. [Sorghum pangenome paper](https://doi.org/10.1038/s41586-026-10229-9)

PanAxis 0.1.0 placed 53,544 HOGs on 10 chromosome axes and retained 1,415 unplaced records. The bundled outputs include an [offline report](examples/sorghum33/output/report.html) with 33 dotplots and a consensus-first cohort plot, as well as [primary coordinates](examples/sorghum33/output/coordinates.tsv.gz), [candidate positions](examples/sorghum33/output/candidates.tsv.gz), and the [run summary](examples/sorghum33/output/summary.json).

![Sorghum collinearity across 33 accessions, with the PanAxis consensus in the first row](examples/sorghum33/output/figures/cohort_collinearity.svg)

*The top row shows the PanAxis consensus. Ribbons link collinear blocks between adjacent rows.*

![Whole-genome dotplot comparing the PanAxis sorghum consensus with BTx623](examples/sorghum33/output/figures/accession-001.svg)

*BTx623 versus the consensus. The axes show consensus HOG rank and BTx623 gene rank.*

![Reverse HOG order in Kamjin on chromosomes 5 through 8, with comparisons to the PanAxis consensus and BTx623](docs/figures/kamjin-reverse-hog-order.png)

*Four regions in Kamjin (PI 660565) show reverse HOG order relative to the PanAxis consensus (top). The same regions show reversed order when BTx623 and Kamjin are compared using single-copy anchors (bottom). Coral marks reverse chains, and gray marks nearby same-chromosome anchors.*

```bash
panaxis build --genes /path/to/sorghum33.genes.tsv.gz --output-dir sorghum33-rebuilt
panaxis locate examples/sorghum33/output/coordinates.tsv.gz HOG038060
```

## Real example with 69 Arabidopsis accessions

The [input gene loci](examples/arabidopsis69/genes.tsv.gz) contain 1,928,005 gene occurrences from the 69 newly assembled *Arabidopsis thaliana* accessions of Lian et al. (2024). This example uses 33,916 original orthogroups (OGs), including multicopy memberships and 6,708 singleton entries from the original grouping. The input field `hog` carries the published OG identifiers. All memberships matched the original gene annotations by exact gene ID. The input uses gene starts from those annotations and leaves coordinates blank for unplaced contigs. It uses the authors’ grouping before annotation-based revisions. [Gene ID audit](examples/arabidopsis69/gene_id_match.tsv) · [Paper](https://doi.org/10.1038/s41588-024-01715-9) · [Source dataset (CC0 1.0)](https://doi.org/10.17617/3.AEOJBL)

PanAxis 0.1.0 placed 33,880 OGs on five chromosome axes and retained 36 unplaced records. The [offline report](examples/arabidopsis69/output/report.html) includes chromosome evidence tracks, 69 whole-genome dotplots, and a consensus-first cohort plot. The [primary coordinates](examples/arabidopsis69/output/coordinates.tsv.gz), [candidate positions](examples/arabidopsis69/output/candidates.tsv.gz), and [run summary](examples/arabidopsis69/output/summary.json) are included.

![Arabidopsis chromosome evidence tracks showing core anchor fraction, median position score, and alternative position fraction](examples/arabidopsis69/output/figures/chromosome_evidence.svg)

*Each window summarizes 100 consecutive OGs along the consensus axis.*

```bash
panaxis build --genes examples/arabidopsis69/genes.tsv.gz --output-dir arabidopsis69-rebuilt
panaxis locate examples/arabidopsis69/output/coordinates.tsv.gz OG0019623 OG0007051
```

## Input and output

Pass a UTF-8 TSV, optionally gzip-compressed, with one row per original gene occurrence.

| Column | Meaning |
|---|---|
| `accession` | Accession identifier |
| `gene` | Gene identifier, unique within the accession |
| `hog` | HOG identifier. Keep all copies, including those on scaffolds |
| `chromosome` | Shared label for homologous chromosomes. Leave blank or use `.` for unplaced loci |
| `position` | Positive integer used to sort genes along the harmonized chromosome direction. A gene rank or gene start is suitable. Leave blank or use `.` for unplaced loci |

Assign homologous chromosome labels and harmonize directions upstream. PanAxis assumes every cohort accession is represented in the input. Homologous chromosomes missing from an accession contribute no shared anchors. The optional `--hog-inventory` is a complete one-ID-per-line list and can include unobserved HOGs. `--chromosome-order Chr01 Chr02` overrides lexical display order.

The output directory contains the following tables and report.

- `coordinates.tsv` has one row per HOG. The primary coordinate is `chromosome` plus a 1-based ordinal `rank` in the consensus gene order. Both fields are empty for unplaced HOGs. `chromosome_hint` can hold an observed chromosome for a HOG whose within-chromosome position is unresolved.
- `candidates.tsv` lists candidate locations, including their two flanking anchors when available. `selected` identifies the primary record. The fractional `position` describes placement relative to the core anchors, and `supporting_accessions` is a JSON array stored in a TSV field.
- `summary.json` records the cohort, support threshold, and counts of genes, HOGs, anchored chromosomes and removed local conflicts.
- `report.html` opens offline and links to figures in `figures/` and per-accession block calls in `collinearity.tsv`. Keep the files together. The report includes chromosome evidence in 100-HOG windows, one whole-genome dotplot per accession, and a cohort plot with the consensus at the top and accessions in lexical order. Cohort ribbons connect adjacent rows on homologous chromosomes. The accession dotplots include interchromosomal matches. Pass `--no-report` for table-only output.

## Method and interpretation

PanAxis chooses HOGs present exactly once across each accession's supplied genome-wide loci and consistently assigned to the same chromosome. Within a chromosome it fixes these anchors by their median rank across accessions. Other HOG occurrences are projected between flanking anchors. A weighted precedence graph only orders candidates within the same anchor interval. Local edges require support from at least two distinct accessions by default.

For a candidate location, each accession contributes its strongest observation. Tight two-sided support contributes 1 vote, wider two-sided support 0.5, and one-sided support 0.25. The score is 100 times the weighted votes divided by the cohort size. Location scores summarize support for an inferred order. They have no base-pair units or probability interpretation. The tables also report chromosome support, interval support, and local ordering support separately. Axes depend on the cohort and input annotations, so use the same built coordinate table when comparing plots or analyses.

The Python API is `panaxis.build_coordinates`, which takes `panaxis.GeneLocus` records. Lower-level consensus and optional collinear-block search and comparison helpers are available in `panaxis.consensus`. Install `.[plot]` to use its dotplot helper.

## Citation and license

If you used PanAxis v0.1.0 in your research, cite the archived release using its [version DOI 10.5281/zenodo.24692377](https://doi.org/10.5281/zenodo.24692377). The citation metadata is available in [CITATION.cff](CITATION.cff).

PanAxis is released under the [MIT License](LICENSE). The [NOTICE](NOTICE) records the provenance of the collinear-block search and includes the upstream BSD-2-Clause license and copyright. The real examples use data from the sources cited in their example sections.
