# enrichVolcano

enrichVolcano turns differential-abundance results into enrichment
figures. The steps:

1.  Read your results.
    [`read_study()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/read_study.md)
    reads a set of study files;
    [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
    reads one DA table from limma, limpa, proteoDA or MSstats.
2.  Get enrichment.
    [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
    runs fgsea, camera and fry.
    [`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md)
    converts results you already have. Both return one validated
    `enrichment` object per test.
3.  Optionally,
    [`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md)
    flags redundant terms so a figure shows each signal once.
4.  Plot.
    [`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md)
    puts the volcano inside a ring of enrichment terms.
    [`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md)
    compares two contrasts term by term.
    [`plot_dot_matrix()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_dot_matrix.md)
    sets every contrast side by side.
5.  Write.
    [`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)
    saves figures to one PDF.

## Quick start

The `yvo` example study is human muscle from 32 people, young and old,
before and after resistance training: 2,106 proteins in 62 samples,
quantified with limpa. It has four group contrasts and two phenotype
contrasts, and ships every sheet a study can have, so the whole workflow
runs on it:

``` r

library(enrichVolcano)

yvo <- read_example("yvo")
#> 2103 of 2106 accessions mapped to Homo sapiens symbols.
#> 2106 of 2106 matrix proteins have DA results.
sets <- load_gene_sets(c("Hallmark", "GO Slim"))
set.seed(1)
res <- run_enrichment(yvo, sets)
#> Up to 10 of 2103 ranked genes tie; fgsea orders tied genes arbitrarily.
#> 18 samples without type2_fcsa_change left out of "Training_x_fCSA".
#> Proteins at FDR < 0.05: Training_Young 6%, Training_Old 0%, Aging 15%,
#> Interaction 0%, Training_x_VL 0%, and Training_x_fCSA 0%.
#> ℹ fry flags most sets where that share is high.
res$fgsea
#> <enrichment> fgsea, score: NES
#> 6 contrasts: Training_Young, Training_Old, Aging, Interaction, Training_x_VL,
#> and Training_x_fCSA
#> 564 rows: GO Slim (348) and Hallmark (216)
#> Dedup: not deduplicated
```

[`read_example()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/read_example.md)
read the study through
[`read_study()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/read_study.md),
which checked that its sheets agree and looked up current gene symbols
for the UniProt accessions.
[`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
returned one result per test; here is the fgsea one drawn around the
volcano:

``` r

plot_volcano_ring(yvo$da, res$fgsea, contrast = "Training_Young", title = "Training, young")
```

![Volcano of Training_Young proteins inside a ring of enriched Hallmark
and GO slim terms](enrichVolcano_files/figure-html/ring-1.png)

Arc fill is NES and arc height is $`-\log_{10}`$(padj). Up-regulated
terms sit on the right half and down-regulated ones on the left, the
most significant at the top. Ticks run from each arc to its leading-edge
proteins in the volcano. The ring takes the twelve most significant
unique terms (padj \< 0.05), in either direction, from every collection
in the object; `databases`, `term_threshold`, `n_terms` and `terms`
change the selection.

## Before enrichVolcano: the DA table

enrichVolcano starts from differential-abundance results; it does not
fit them. For label-free data we suggest limpa (Li et al. 2025). It
models missing values instead of imputing them (Li and Smyth 2023),
down-weights protein values that rest on few detected peptides, and
returns a limma fit. The complete matrix and precision weights it
produces are the inputs camera and fry need here. The limpa paper is a
preprint and no independent benchmark has compared it with the
alternatives, so this is our preference, not a settled ranking.

MSstats (Kohler et al. 2023) and msqrob2 (Sticker et al. 2020) are
peer-reviewed alternatives. proteoDA (Thurman et al. 2023) wraps limma
for a standard analysis, and limma itself (Ritchie et al. 2015) works on
any complete matrix.
[`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
reads limma, limpa, proteoDA and MSstats tables as they are, and any
other table once you name its columns.

## Your data

A study is up to five tables, in one Excel workbook (one sheet each) or
a folder of CSV files:

| Sheet | Columns | Needed for |
|----|----|----|
| `da_results` | `protein`, `contrast`, `logFC`, `t` or `p`, `padj`, optional `abundance` | everything |
| `matrix` | protein IDs, then one column per sample | camera, fry |
| `samples` | `sample`, `group`, optional `subject`, optional covariates | camera, fry |
| `contrasts` | `name`, `expression`, e.g. `Post - Pre`, optional `trait` | camera, fry |
| `weights` | shaped like `matrix` | optional precision weights |

[`read_study()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/read_study.md)
reads either form and checks that the sheets agree by name: matrix
columns against `samples$sample`, every group in a contrast against
`samples$group`, and the contrasts in `da_results` against the
`contrasts` sheet. Group names must be plain names (letters, digits, `.`
and `_`), because `-` inside one would read as subtraction. An
interaction is a difference of differences:
`(BFR_T2 - BFR_T1) - (HLRT_T2 - HLRT_T1)`.

The `da_results` sheet can use each tool’s own column names;
[`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
recognises limma and limpa `topTable()`, proteoDA and MSstats output,
and takes column arguments for anything else. Proteins are ranked by the
moderated t where the table has one, otherwise by the signed
$`-\log_{10}`$ p-value (Reimand et al. 2019), or by the signed
$`-\log_{10}`$ padj when that is all the table has.

The package ships two studies in this format:

``` r

read_example()[c("name", "species")]
#>   name           species
#> 1  yvo      Homo sapiens
#> 2 mito Rattus norvegicus
```

`yvo` includes every sheet; `mito` ships DA results only.

## Choose gene-set collections

Hallmark and GO slim make a good default pair for figures. The 50
Hallmark sets each summarise one well-defined biological state (Liberzon
et al. 2015), and the GO Consortium’s generic slim keeps a small set of
broad terms from the Gene Ontology (Ashburner et al. 2000; Gene Ontology
Consortium 2023). Both are built to avoid overlapping terms, so every
arc says something different. Larger collections such as <GO:BP> or
Reactome find more specific terms but need
[`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md).

[`load_gene_sets()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/load_gene_sets.md)
fetches them for human, mouse or rat. Hallmark, Reactome, KEGG MEDICUS
and <GO:BP> come from MSigDB (Liberzon et al. 2011) through msigdbr,
mouse and rat through orthologs. The GO slim is the biological-process
part of the GO Consortium’s generic slim, pinned in the package, with
genes taken from the species’ annotation package (org.Hs.eg.db,
org.Mm.eg.db or org.Rn.eg.db), counting genes annotated to each term or
any of its descendants:

``` r

lengths(sets)
#> Hallmark  GO Slim 
#>       50       69
attr(sets, "versions")
#> $species
#> [1] "Homo sapiens"
#> 
#> $annotation
#> [1] "org.Hs.eg.db 3.23.1"
#> 
#> $msigdbr
#> [1] "26.1.1"
#> 
#> $go_slim
#> [1] "go/releases/2026-07-26/subsets/goslim_generic.owl"
```

Every set is kept here.
[`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
tests sets with 15 to 500 of their genes measured in the data
(`min_size`, `max_size`). Each collection is tested as its own family,
so padj is corrected within it. `attr(sets, "versions")` records what to
cite in your methods.

## Run the enrichment

[`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
tests each contrast against those collections. The quick start ran all
three tests on `yvo`:

``` r

names(res)
#> [1] "fgsea"  "camera" "fry"
res$camera
#> <enrichment> cameraPR, score: signed -log10(FDR)
#> 6 contrasts: Training_Young, Training_Old, Aging, Interaction, Training_x_VL,
#> and Training_x_fCSA
#> 564 rows: GO Slim (348) and Hallmark (216)
#> Dedup: not deduplicated
```

The three tests answer different questions. fgsea (Korotkevich et
al. 2019), a fast GSEA (Subramanian et al. 2005), and camera (Wu and
Smyth 2012) are competitive: did a set move more than the other genes?
fry, the fast form of roast (Wu et al. 2010), is self-contained: did it
move at all? fgsea ranks proteins by the DA results; camera and fry
refit limma (Ritchie et al. 2015) on the matrix, which must have no
missing values, using the `samples` and `contrasts` sheets. When a gene
has several proteins, the most abundant one represents it.

A `subject` column marks repeated measures. By default the samples of
one subject are treated as correlated (`subject_effect = "block"`; Smyth
et al. 2005). fry handles that directly. camera cannot, so `cameraPR()`
on the blocked fit replaces it, which is why `res$camera` above reports
`cameraPR`. `subject_effect = "fixed"` puts subject in the design
instead. camera assumes a correlation between genes in a set; limma’s
default is 0.01, and `inter_gene_cor = NA` estimates it from the data
(unblocked designs only), which can change results substantially.

Read the three together, because they fail in different ways:

- fgsea treats proteins as independent. Proteins in a set are
  co-regulated, which makes its p-values too small (Goeman and Bühlmann
  2007; Wu and Smyth 2012). camera allows for that correlation, so a
  term fgsea calls and camera does not deserves less weight.
- fry’s question is easy to satisfy. Where a large share of proteins
  change, most sets contain some of them, and self-contained tests flag
  a large fraction of sets (Goeman and Bühlmann 2007; Geistlinger et
  al. 2021). When fry runs,
  [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
  prints each contrast’s share of proteins at FDR \< 0.05 so you can
  judge this: 15% for Aging and 6% for Training_Young here.
- All three test against the proteins measured, not the genome. Sets are
  cut to the detected proteins before the size filter. A genome-wide
  background is the most common flaw in published enrichment analyses
  (Wijesooriya et al. 2022).

Each result is an `enrichment` object, so every figure reads any of
them:

``` r

plot_volcano_ring(yvo$da, res$fry, contrast = "Aging", title = "Aging, fry")
```

![Volcano of the Aging contrast ringed by gene sets tested with
fry](enrichVolcano_files/figure-html/run-ring-1.png)

## Convert enrichment you already have

[`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md)
reads enrichment results you computed elsewhere. The package ships YvO’s
published fgsea results, from the original proteoDA analysis, in the
form fgsea wrote them:

``` r

ex <- as_enrichment(read.csv(
  system.file("extdata", "examples", "yvo_fgsea.csv.gz", package = "enrichVolcano")
))
#> Reading "fgsea" results.
ex
#> <enrichment> fgsea, score: NES
#> 4 contrasts: Aging, Training_Young, Training_Old, and Interaction
#> 5570 rows: GO Slim (108), GO:BP (3946), Hallmark (144), KEGG (84), and Reactome
#> (1288)
#> Dedup: precomputed
```

It recognised fgsea output from its columns and split the table by its
`contrast` column. Every tool below ends in the same object. Pass one
table per contrast as a named list, or one table with a `contrast`
column.

### fgsea

``` r

res <- fgsea::fgsea(pathways, stats = ranks)
x <- as_enrichment(list(Aging = res), database = "Hallmark")
```

The score is the normalised enrichment score (NES): how far the gene set
sits toward the top or bottom of the ranking, scaled so sets of
different sizes compare. `database` labels every row when the table has
no `database` column.

### clusterProfiler

``` r

res <- clusterProfiler::gseGO(gene_list, ont = "BP", OrgDb = org.Hs.eg.db::org.Hs.eg.db)
x <- as_enrichment(list(Aging = res), database = "GO:BP")
```

The `gseaResult` object from clusterProfiler (Wu et al. 2021) is read
directly. The score is NES and the leading edge comes from
`core_enrichment`.

### limma: fry and mroast

``` r

res <- limma::fry(y, index = gene_sets, design = design, contrast = contrast)
x <- as_enrichment(list(Aging = res), database = "Hallmark")
```

fry and mroast are self-contained tests: they ask whether the genes in a
set changed at all, without reference to genes outside it. Neither
reports an effect size like NES, or a leading edge. The score is
therefore $`-\log_{10}`$(FDR), signed by the reported direction, and the
figure’s legend says so. The table below has fry’s shape; the numbers
are invented to show the conversion.

``` r

fry_res <- data.frame(
  NGenes = c(200, 150, 180, 160),
  Direction = c("Up", "Up", "Down", "Down"),
  PValue = c(1e-6, 4e-4, 2e-5, 3e-3),
  FDR = c(4e-6, 8e-4, 4e-5, 4e-3),
  PValue.Mixed = c(1e-7, 1e-4, 1e-5, 1e-3),
  FDR.Mixed = c(4e-7, 2e-4, 2e-5, 1e-3),
  row.names = c(
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_MYOGENESIS",
    "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_APOPTOSIS"
  )
)
fry_x <- as_enrichment(list(Training_Young = fry_res), database = "Hallmark")
#> Reading "fry" results.
```

``` r

plot_volcano_ring(yvo$da, fry_x, contrast = "Training_Young", title = "fry")
```

![Volcano ring drawn from fry results, with arcs coloured by signed
-log10 FDR and no tick
lines](enrichVolcano_files/figure-html/fry-ring-1.png)

With no NES to encode, arc fill carries the signed $`-\log_{10}`$(FDR)
and arc height switches to set size, so the two channels show different
facts.

### limma: camera and cameraPR

``` r

res <- limma::camera(y, index = gene_sets, design = design, contrast = contrast)
x <- as_enrichment(list(Aging = res), enrichment_test = "camera", database = "Hallmark")
```

camera and cameraPR are competitive tests, like fgsea: they ask whether
a set changed more than the genes outside it. Their default output has
identical columns, so
[`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md)
cannot tell them apart and asks you to name the test with
`enrichment_test`. camera run with `inter.gene.cor = NA` adds a
`Correlation` column and is recognised automatically.

### Over-representation analysis

``` r

up <- enrichR::enrichr(up_genes, "GO_Biological_Process_2023")[[1]]
down <- enrichR::enrichr(down_genes, "GO_Biological_Process_2023")[[1]]
up$direction <- "up"
down$direction <- "down"
x <- as_enrichment(
  list(Aging = rbind(up, down)),
  enrichment_test = "ora",
  term = "Term", padj = "Adjusted.P.value", p = "P.value", leading_edge = "Genes"
)
```

Over-representation asks whether a gene list overlaps a set more than
chance predicts; it has no direction of its own. Run it on up- and
down-regulated genes separately and stack the two with a `direction`
column. The score is signed $`-\log_{10}`$(padj).

### Anything else

``` r

x <- as_enrichment(
  list(Aging = my_table),
  enrichment_test = "custom",
  term = "set", score = "stat", padj = "q", size = "n", score_type = "z"
)
```

Name the columns and, optionally, what the score is; `score_type`
becomes the legend title.

## Deduplicate

Related gene sets often reach significance together. In <GO:BP> or
Reactome, one biological signal can light up a dozen overlapping terms.
[`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md)
flags all but one per cluster as `"redundant"`, and plots hide redundant
terms by default (`collapse = TRUE`). No row is removed and no p-value
changes: the multiple-testing correction already covered every term, so
redundancy is a display decision.

``` r

res <- run_enrichment(yvo, sets) |> dedup_terms(sets)
x <- dedup_terms(x, sets, similarity = "jaccard")
x <- dedup_terms(x, sets, method = "collapse_pathways", stats = list(Aging = ranks))
```

[`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md)
takes one enrichment object or the list
[`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
returns, and the collections from
[`load_gene_sets()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/load_gene_sets.md)
or your own named list of gene vectors. The 0.375 cutoff is
EnrichmentMap’s preset, not a validated optimum; lower it to merge more.

Within each contrast and database, significant terms are walked from the
smallest padj. A term is redundant when its gene set is similar enough
to a term already kept:

- `similarity = "combined"` (default, cutoff 0.375) is the EnrichmentMap
  coefficient (Merico et al. 2010; Reimand et al. 2019): the mean of the
  Jaccard index and the overlap coefficient. The overlap coefficient
  catches a small set nested inside a large one, which Jaccard alone
  misses.
- `similarity = "jaccard"` (cutoff 0.5) is shared genes over all genes
  in either set.

`method = "collapse_pathways"` is a different kind of rule. It calls
[`fgsea::collapsePathways()`](https://rdrr.io/pkg/fgsea/man/collapsePathways.html),
which asks whether a term is still enriched once the genes of a more
significant term are conditioned on. That is a new statistical test, so
it needs the ranking each contrast was tested on, works only for ranked
GSEA results, and should be reported as its own analysis. Call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first; it permutes.

The published fgsea results carry flags computed upstream with the
Jaccard rule.
[`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md)
keeps them and records the object as `precomputed`:

``` r

table(ex@results$dedup_status, ex@results$database, useNA = "ifany")
#>            
#>             GO Slim GO:BP Hallmark KEGG Reactome
#>   kept           34   173       22   20      292
#>   redundant       0    79        0   35      261
#>   <NA>           74  3694      122   29      735
```

Hallmark and GO slim lose nothing because both are built to be
non-redundant. Deduplication matters for large collections such as
Reactome:

``` r

reactome <- load_gene_sets("Reactome")
set.seed(1)
aging <- run_enrichment(yvo, reactome, tests = "fgsea")$fgsea
#> Up to 10 of 2103 ranked genes tie; fgsea orders tied genes arbitrarily.
aging <- dedup_terms(aging, reactome)
plot_volcano_ring(yvo$da, aging, contrast = "Aging", title = "Aging, Reactome")
#> 1 term label runs past three lines, so the ring draws smaller to fit:
#> "REACTOME_ABC_FAMILY_PROTEINS_MEDIATED_TRANSPORT".
#> ℹ Shorter names go in `labels`, such as `labels = c(TERM = "Short name")`.
#> ℹ `list_labels()` shows every term and the label it gets.
```

![Volcano of the Aging contrast ringed by Reactome terms with redundant
terms hidden](enrichVolcano_files/figure-html/reactome-1.png)

## Compare two contrasts

[`plot_scatter()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_scatter.md)
plots every term’s score in one contrast against its score in another.
It answers two kinds of question, set by `comparison`. The examples
below draw from the published fgsea results, `ex`; `res$fgsea` works the
same way.

The default, `comparison = "concordance"`, asks whether two conditions
regulate the same pathways. Terms in the red top-right and bottom-left
quadrants move the same way in both.

``` r

plot_scatter(ex, "Training_Young", "Training_Old", databases = c("Hallmark", "GO Slim"))
```

![Scatter of NES in trained young against trained old, with most
significant terms in the concordant
quadrants](enrichVolcano_files/figure-html/concordance-1.png)

`comparison = "reversal"` asks whether one condition undoes another. The
blue quadrants hold the answer: a pathway raised by aging and lowered by
training, or the reverse. The reference line becomes $`y = -x`$.

``` r

plot_scatter(ex, "Aging", "Training_Old",
  comparison = "reversal", databases = c("Hallmark", "GO Slim")
)
```

![Scatter of NES in aging against trained old, with most significant
terms in the reversed
quadrants](enrichVolcano_files/figure-html/reversal-1.png)

A term counts as significant in a contrast when its padj is below
`term_threshold` (0.05). The colour says whether that holds in one
contrast or both, using the `up`, `down` and `both` colours of
[`plot_theme()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_theme.md).
Pathways are judged on the false discovery rate alone: scores that
combine effect size with p, such as the $`\pi`$-value (Xiao et
al. 2014), are defined for single proteins, not gene sets.

The corner counts and the share in the subtitle use significant terms
only. Spearman’s $`\rho`$ uses every plotted term, with a 95% Fieller
interval (Fieller et al. 1957) when the correlation package (Makowski et
al. 2020) is installed. The caption gives the number of plotted and
significant terms.

`colour_by` and `shape_by` take any per-term column, for example
`colour_by = "database"`. `databases` and `collapse` work as they do for
the ring, and `label_n` and `label_min_size` set which terms are named.

## See every contrast at once

[`plot_dot_matrix()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_dot_matrix.md)
puts terms in rows and contrasts in columns. Fill is the score, as on
the ring. Dot area is $`-\log_{10}`$(padj), capped at 4, and a black
ring marks the cells below `term_threshold`; the FDR key rings the sizes
that pass. Read significance from the ring: area is judged less
accurately than position (Cleveland and McGill 1984). The layout is the
one clusterProfiler uses for `compareCluster()` results (Wu et
al. 2021).

``` r

plot_dot_matrix(res$fgsea, n_terms = 4)
```

![Dot matrix of enrichment terms in rows against six contrasts in
columns, grouped by the contrast that chose each
term](enrichVolcano_files/figure-html/matrix-1.png)

Contrasts are taken left to right. Each contributes its `n_terms` most
significant terms in each direction that an earlier contrast has not
taken, so a term appears once. Rows are grouped by the contrast that
chose them, each group on a tint of its own colour and named on the
left, and a box marks that contrast’s column. Dots shrink as rows are
added so that they never touch. `contrasts` picks and orders the
columns; `terms` names the rows yourself.

Two strips are optional. `leading_edge = TRUE` adds each row’s share of
the set in the leading edge, for fgsea results, in the group’s colour.
`counts = TRUE` adds the number of significant terms per contrast, up
above zero and down below, by collection; the score and FDR keys move to
its left and the collection key to its right. Choose the collection
colours with `plot_theme(database_colours = c(Hallmark = "#1B9E77"))`.

``` r

plot_dot_matrix(res$fgsea, n_terms = 4, leading_edge = TRUE, counts = TRUE)
```

![The same dot matrix with a leading-edge bar beside each row and counts
of significant terms under each
contrast](enrichVolcano_files/figure-html/matrix-strips-1.png)

## Phenotype contrasts

A group contrast asks how two conditions differ. A phenotype contrast
asks whether abundance tracks a measurement: do the people whose muscle
grew most also change a pathway most? Add a numeric column to the sample
sheet and name it in a `trait` column of the contrast sheet:

``` r

yvo$contrasts
#>              name                                        expression
#> 1  Training_Young                            Young_Post - Young_Pre
#> 2    Training_Old                                Old_Post - Old_Pre
#> 3           Aging                               Old_Pre - Young_Pre
#> 4     Interaction   (Old_Post - Old_Pre) - (Young_Post - Young_Pre)
#> 5   Training_x_VL (Young_Post - Young_Pre + Old_Post - Old_Pre) / 2
#> 6 Training_x_fCSA (Young_Post - Young_Pre + Old_Post - Old_Pre) / 2
#>                 trait
#> 1                <NA>
#> 2                <NA>
#> 3                <NA>
#> 4                <NA>
#> 5 vl_thickness_change
#> 6   type2_fcsa_change
head(yvo$samples, 3)
#>       sample   group subject vl_thickness_change type2_fcsa_change
#> 1 OP_S06_Pre Old_Pre  OP_S06              -0.679                NA
#> 2 OP_S11_Pre Old_Pre  OP_S11              -0.715                NA
#> 3 OP_S12_Pre Old_Pre  OP_S12              -0.166                NA
```

`vl_thickness_change` is each participant’s change in vastus lateralis
thickness over training, as a z-score. With a trait, the expression’s
arithmetic applies to the groups’ slopes on the trait instead of their
means. `Training_x_VL` is therefore the Post slope minus the Pre slope,
averaged over young and old: the training response per standard
deviation of muscle growth.

camera and fry fit `~ 0 + group + group:trait`, one model per trait, so
the group contrasts are untouched. Samples without a trait value are
left out of that trait’s contrasts, with a message; `type2_fcsa_change`
is missing for nine participants. fgsea ranks on the trait contrast’s
rows of `da_results`, so your DA tool has to fit the same contrast. The
`yvo` trait rows were fitted with limma on the limpa matrix.

``` r

plot_volcano_ring(yvo$da, res$camera, contrast = "Training_x_VL", title = "Training response by muscle growth")
```

![Volcano of the training response per unit of muscle growth, ringed by
terms tested with
camera](enrichVolcano_files/figure-html/trait-ring-1.png)

The three tests disagree here, and the disagreement is the result:

``` r

vapply(res, function(x) {
  r <- x@results
  sum(r$padj[r$contrast == "Training_x_VL"] < 0.05)
}, integer(1))
#>  fgsea camera    fry 
#>     23     16      0
```

Two of 2,106 proteins pass FDR 0.05 for this contrast. fry, which asks
whether a set’s proteins changed at all, finds nothing. fgsea and camera
find sets whose proteins lean the same way without any one of them
standing out. That is a coordinated but weak signal, and with 32 people
one or two can set a slope. Before reporting a trait result, plot the
trait against the proteins or the set average and look for the points
that carry it. camera and ROAST, which fry approximates, are valid for
any contrast of a linear model (Wu and Smyth 2012; Wu et al. 2010);
validity does not make a small sample large.

## Change the look

[`plot_theme()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_theme.md)
holds the palette; the plot arguments hold the layout.

``` r

plot_volcano_ring(yvo$da, res$fgsea,
  contrast = "Training_Young",
  theme = plot_theme(palette = "okabe"),
  label_genes = c("SDHA", "COX4I1")
)
```

The arguments you will reach for most:

- `volcano_radius`, `ring_radius`, `ring_thickness`: the size of the
  volcano and where the ring sits around it.
- `arc_height_range`: shortest and tallest arc.
- `arc_span`: `"auto"` spreads a one-way ring over the whole circle.
- `label_genes`: the proteins that get text.
- `labels`, `label_size`: the label style or your own names (see below),
  and their size.

## Name the terms

Hallmark and GO slim terms carry labels written for the package, in two
styles. `"short"`, the default, fits two lines on the ring; `"clean"`
spells every word out. Any other term, including one from your own gene
sets, loses its database prefix and underscores and is title-cased.

[`list_labels()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/list_labels.md)
picks terms the way the ring does and lists each once, with both styles:

``` r

lbl <- list_labels(res$fgsea)
knitr::kable(head(lbl[, c("term", "clean", "short")]))
```

| term | clean | short |
|:---|:---|:---|
| HALLMARK_OXIDATIVE_PHOSPHORYLATION | Oxidative Phosphorylation | OXPHOS |
| GOSLIM_GENERATION_OF_PRECURSOR_METABOLITES_AND_ENERGY | Generation of Precursor Metabolites and Energy | Precursor Metabolites& Energy |
| GOSLIM_CYTOPLASMIC_TRANSLATION | Cytoplasmic Translation | Cytoplasmic Translation |
| GOSLIM_MUSCLE_SYSTEM_PROCESS | Muscle System Process | Muscle System Process |
| GOSLIM_MITOCHONDRION_ORGANIZATION | Mitochondrion Organization | Mitochondrion Organization |
| GOSLIM_TRANSMEMBRANE_TRANSPORT | Transmembrane Transport | Transmembrane Transport |

To rename terms, write the list to CSV, edit the `label` column and pass
the table back. Write a line break as `\n`:

``` r

write.csv(list_labels(res$fgsea), "labels.csv", row.names = FALSE)
plot_volcano_ring(yvo$da, res$fgsea, contrast = "Aging", labels = read.csv("labels.csv"))
```

`labels = "clean"` switches style, a named vector renames a few terms,
and a function names every term your own way:

``` r

plot_scatter(res$fgsea, "Training_Young", "Training_Old", labels = "clean")
plot_volcano_ring(yvo$da, res$fgsea,
  contrast = "Aging",
  labels = c(HALLMARK_OXIDATIVE_PHOSPHORYLATION = "Mito respiration")
)
plot_volcano_ring(yvo$da, res$fgsea,
  contrast = "Aging",
  labels = function(term) gsub("_", " ", sub("^[A-Z]+_", "", term))
)
```

## Make a figure fit

Two cases need a line of your own code.

**Long term names in a ring.** A ring keeps every label on the page by
drawing itself smaller, so a few long names shrink the whole figure. The
labels shipped for Hallmark and GO Slim fit two lines. Names from other
collections are drawn in full, and
[`plot_volcano_ring()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/plot_volcano_ring.md)
tells you which ones run past three lines.
[`list_labels()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/list_labels.md)
shows what will be drawn; give the long ones a shorter name, with `\n`
where you want the line to break:

``` r

list_labels(x, contrast = "Aging")
plot_volcano_ring(da, x, contrast = "Aging", labels = c(
  GOBP_MITOCHONDRIAL_ELECTRON_TRANSPORT_NADH_TO_UBIQUINONE = "Complex I\nelectron transport"
))
```

Drawing fewer terms (`n_terms = 8`) also gives each label more room.

**A dot matrix with many rows.**
[`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)
gives each figure a 7.5 in tall page, which suits about 30 rows. Past
that, allow 0.18 in per row plus 2 in for the axis and count bars:

``` r

p <- plot_dot_matrix(res$fgsea, leading_edge = TRUE, counts = TRUE)
rows <- length(unique(res$fgsea@results$term[res$fgsea@results$padj < 0.05]))
write_plot(list(Matrix = p), "matrix.pdf", height = max(7.5, 2 + 0.18 * rows))
```

That count is an upper bound: the matrix draws at most `n_terms` terms
each way per contrast. To draw less, pick columns with `contrasts =` or
lower `n_terms`.

## Write figures and tables

Every plot function returns one ggplot.
[`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md)
takes a named list of them and writes one PDF. Page 1 is a composite
lettered A, B, C in list order. Each later page holds one panel at full
size, headed by its letter and name. Fonts are embedded.

``` r

panels <- list(
  "Training, young" = plot_volcano_ring(yvo$da, res$fgsea, contrast = "Training_Young"),
  "Training, old" = plot_volcano_ring(yvo$da, res$fgsea, contrast = "Training_Old"),
  "Young against old" = plot_scatter(res$fgsea, "Training_Young", "Training_Old")
)
```

``` r

write_plot(panels, "training.pdf", design = "AB\nCC", caption = "fgsea, Hallmark and GO slim")
```

A dot matrix with many rows needs a taller page than the 7 by 7.5 inch
default; set `height` in
[`write_plot()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/write_plot.md).

To see a composite on screen, pass the list to
[`patchwork::wrap_plots()`](https://patchwork.data-imaginist.com/reference/wrap_plots.html):

``` r

patchwork::wrap_plots(panels[1:2], ncol = 2)
```

![Two volcano rings side by side for trained young and trained
old](enrichVolcano_files/figure-html/composite-1.png)

The results of a test are a data frame in its `results` slot.
Leading-edge genes are a list column, so join them before writing a CSV:

``` r

tbl <- res$fgsea@results
tbl$leading_edge <- vapply(tbl$leading_edge, paste, character(1), collapse = ";")
write.csv(tbl, "yvo_fgsea.csv", row.names = FALSE)
```

## References

Ashburner M, Ball CA, Blake JA, et al. (2000). Gene Ontology: tool for
the unification of biology. *Nature Genetics* 25:25-29.
<https://doi.org/10.1038/75556>

Cleveland WS, McGill R (1984). Graphical perception: theory,
experimentation, and application to the development of graphical
methods. *Journal of the American Statistical Association* 79:531-554.
<https://doi.org/10.1080/01621459.1984.10478080>

Fieller EC, Hartley HO, Pearson ES (1957). Tests for rank correlation
coefficients. I. *Biometrika* 44:470-481.
<https://doi.org/10.1093/biomet/44.3-4.470>

Geistlinger L, Csaba G, Santarelli M, et al. (2021). Toward a gold
standard for benchmarking gene set enrichment analysis. *Briefings in
Bioinformatics* 22:545-556. <https://doi.org/10.1093/bib/bbz158>

Goeman JJ, Bühlmann P (2007). Analyzing gene expression data in terms of
gene sets: methodological issues. *Bioinformatics* 23:980-987.
<https://doi.org/10.1093/bioinformatics/btm051>

Gene Ontology Consortium (2023). The Gene Ontology knowledgebase in
2023. *Genetics* 224:iyad031. <https://doi.org/10.1093/genetics/iyad031>

Kohler D, Staniak M, Tsai TH, et al. (2023). MSstats version 4.0:
statistical analyses of quantitative mass spectrometry-based proteomic
experiments with chromatography-based quantification at scale. *Journal
of Proteome Research* 22:1466-1482.
<https://doi.org/10.1021/acs.jproteome.2c00834>

Korotkevich G, Sukhov V, Sergushichev A (2019). Fast gene set enrichment
analysis. *bioRxiv*. <https://doi.org/10.1101/060012>

Li M, Smyth GK (2023). Neither random nor censored: estimating
intensity-dependent probabilities for missing values in label-free
proteomics. *Bioinformatics* 39:btad200.
<https://doi.org/10.1093/bioinformatics/btad200>

Li M, Cobbold SA, Smyth GK (2025). Quantification and differential
analysis of mass spectrometry proteomics data with probabilistic
recovery of information from missing values. *bioRxiv*.
<https://doi.org/10.1101/2025.04.28.651125>

Liberzon A, Subramanian A, Pinchback R, et al. (2011). Molecular
signatures database (MSigDB) 3.0. *Bioinformatics* 27:1739-1740.
<https://doi.org/10.1093/bioinformatics/btr260>

Liberzon A, Birger C, Thorvaldsdottir H, et al. (2015). The Molecular
Signatures Database hallmark gene set collection. *Cell Systems*
1:417-425. <https://doi.org/10.1016/j.cels.2015.12.004>

Makowski D, Ben-Shachar MS, Patil I, Lüdecke D (2020). Methods and
algorithms for correlation analysis in R. *Journal of Open Source
Software* 5:2306. <https://doi.org/10.21105/joss.02306>

Merico D, Isserlin R, Stueker O, Emili A, Bader GD (2010). Enrichment
Map: a network-based method for gene-set enrichment visualization and
interpretation. *PLoS ONE* 5:e13984.
<https://doi.org/10.1371/journal.pone.0013984>

Reimand J, Isserlin R, Voisin V, et al. (2019). Pathway enrichment
analysis and visualization of omics data using g:Profiler, GSEA,
Cytoscape and EnrichmentMap. *Nature Protocols* 14:482-517.
<https://doi.org/10.1038/s41596-018-0103-9>

Ritchie ME, Phipson B, Wu D, et al. (2015). limma powers differential
expression analyses for RNA-sequencing and microarray studies. *Nucleic
Acids Research* 43:e47. <https://doi.org/10.1093/nar/gkv007>

Smyth GK, Michaud J, Scott HS (2005). Use of within-array replicate
spots for assessing differential expression in microarray experiments.
*Bioinformatics* 21:2067-2075.
<https://doi.org/10.1093/bioinformatics/bti270>

Sticker A, Goeminne L, Martens L, Clement L (2020). Robust summarization
and inference in proteome-wide label-free quantification. *Molecular &
Cellular Proteomics* 19:1209-1219.
<https://doi.org/10.1074/mcp.RA119.001624>

Subramanian A, Tamayo P, Mootha VK, et al. (2005). Gene set enrichment
analysis: a knowledge-based approach for interpreting genome-wide
expression profiles. *PNAS* 102:15545-15550.
<https://doi.org/10.1073/pnas.0506580102>

Thurman TJ, Washam CL, Alkam D, et al. (2023). proteoDA: a package for
quantitative proteomics. *Journal of Open Source Software* 8:5184.
<https://doi.org/10.21105/joss.05184>

Wijesooriya K, Jadaan SA, Perera KL, Kaur T, Ziemann M (2022). Urgent
need for consistent standards in functional enrichment analysis. *PLOS
Computational Biology* 18:e1009935.
<https://doi.org/10.1371/journal.pcbi.1009935>

Wu D, Lim E, Vaillant F, et al. (2010). ROAST: rotation gene set tests
for complex microarray experiments. *Bioinformatics* 26:2176-2182.
<https://doi.org/10.1093/bioinformatics/btq401>

Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting
for inter-gene correlation. *Nucleic Acids Research* 40:e133.
<https://doi.org/10.1093/nar/gks461>

Wu T, Hu E, Xu S, et al. (2021). clusterProfiler 4.0: a universal
enrichment tool for interpreting omics data. *The Innovation* 2:100141.
<https://doi.org/10.1016/j.xinn.2021.100141>

Xiao Y, Hsiao TH, Suresh U, et al. (2014). A novel significance score
for gene selection and ranking. *Bioinformatics* 30:801-807.
<https://doi.org/10.1093/bioinformatics/btr671>
