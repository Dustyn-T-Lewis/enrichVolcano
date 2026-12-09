# enrichVolcano

enrichVolcano turns differential-abundance results into gene-set
enrichment figures: a volcano inside a ring of terms, a scatter
comparing two contrasts, and a dot matrix of terms by contrasts.

## Install

``` r

install.packages("remotes")
remotes::install_github("Dustyn-T-Lewis/enrichVolcano")
```

3.0.0 removed functions and arguments; `NEWS.md` lists them. Code
written for 2.x runs on the last 2.x release:

``` r

remotes::install_github("Dustyn-T-Lewis/enrichVolcano@v2.3.1")
```

## Workflow

| Step | Function | What it does |
|----|----|----|
| Read | [`read_study()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/read_study.md), [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md) | Reads a study workbook or folder, or one DA table from limma, limpa, proteoDA or MSstats |
| Gene sets | [`load_gene_sets()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/load_gene_sets.md) | Hallmark, GO slim, Reactome, KEGG or <GO:BP> for human, mouse or rat |
| Enrich | [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md), [`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md) | Runs fgsea, camera and fry, or converts results you already have |
| Dedup | [`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md) | Flags redundant terms for display; no p-value changes |
| Plot | [`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md), [`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md), [`plot_dot_matrix()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_dot_matrix.md) | One contrast, two contrasts, all contrasts |
| Write | [`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md) | One PDF with embedded fonts |

enrichVolcano starts from a differential-abundance table. To get one
from label-free proteomics we suggest limpa; MSstats, msqrob2, proteoDA
and limma are alternatives. The vignette gives the reasons and the
references.

## Example

The `yvo` example is human muscle from 32 people, young and old, before
and after resistance training.

``` r

library(enrichVolcano)

yvo <- read_example("yvo")
sets <- load_gene_sets(c("Hallmark", "GO Slim"))
set.seed(1)
res <- run_enrichment(yvo, sets)
```

One contrast, with its volcano:

``` r

plot_volcano_ring(yvo$da, res$fgsea, contrast = "Training_Young", title = "Training, young")
```

![A volcano plot ringed by enrichment arcs coloured by normalised
enrichment score](reference/figures/README-ring-1.png)

Two contrasts, term by term:

``` r

plot_scatter(res$fgsea, "Training_Young", "Training_Old")
```

![Scatter of enrichment scores in trained young against trained old
muscle](reference/figures/README-scatter-1.png)

Every contrast, including the two phenotype contrasts:

``` r

plot_dot_matrix(res$fgsea, n_terms = 3)
```

![Dot matrix of enrichment terms in rows against six contrasts in
columns](reference/figures/README-matrix-1.png)

## Phenotype contrasts

A `trait` column in the contrast sheet turns a contrast of group means
into a contrast of slopes on a numeric sample column, so the same three
tests ask whether a pathway tracks a phenotype. `Training_x_VL` above is
the training response per standard deviation of muscle growth.

The documentation and a full walkthrough are on the site:
<https://Dustyn-T-Lewis.github.io/enrichVolcano/>.
