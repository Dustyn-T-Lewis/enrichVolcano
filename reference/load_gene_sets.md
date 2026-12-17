# Load gene-set collections for enrichment

Fetches collections at the versions installed on this machine and
records those versions, so an analysis can state exactly what it tested.

## Usage

``` r
load_gene_sets(databases = c("Hallmark", "GO Slim"), species = "Homo sapiens")
```

## Arguments

- databases:

  Any of `"Hallmark"`, `"GO Slim"`, `"Reactome"`, `"KEGG"`, `"GO:BP"`.

- species:

  `"Homo sapiens"`, `"Mus musculus"` or `"Rattus norvegicus"`.

## Value

A named list of collections, each a named list of gene symbols, with a
`versions` attribute (msigdbr, GO slim release, annotation package,
species).

## Details

- `"Hallmark"`, `"Reactome"`, `"KEGG"` (KEGG MEDICUS) and `"GO:BP"` come
  from msigdbr; mouse and rat sets are human sets mapped through
  orthologs.

- `"GO Slim"` is the biological-process part of the GO Consortium's
  generic slim, pinned in this package (release 2026-07-26), with each
  term's genes taken from the species' annotation package, counting
  genes annotated to the term or any of its descendants. Sets are named
  like `GOSLIM_PROTEIN_FOLDING`.

Every set is kept, whatever its size.
[`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
filters on the genes measured in your data, and corrects p-values within
each collection.

## References

Liberzon A, Subramanian A, Pinchback R, et al. (2011). Molecular
signatures database (MSigDB) 3.0. Bioinformatics 27(12):1739-1740.
[doi:10.1093/bioinformatics/btr260](https://doi.org/10.1093/bioinformatics/btr260)

Liberzon A, Birger C, Thorvaldsdottir H, et al. (2015). The Molecular
Signatures Database hallmark gene set collection. Cell Systems
1(6):417-425.
[doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004)

Ashburner M, Ball CA, Blake JA, et al. (2000). Gene Ontology: tool for
the unification of biology. Nature Genetics 25(1):25-29.
[doi:10.1038/75556](https://doi.org/10.1038/75556)

Gene Ontology Consortium (2023). The Gene Ontology knowledgebase in
2023. Genetics 224(1):iyad031.
[doi:10.1093/genetics/iyad031](https://doi.org/10.1093/genetics/iyad031)

## See also

Other enrichment:
[`dedup_terms()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/dedup_terms.md),
[`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)

## Examples

``` r
# \donttest{
sets <- load_gene_sets("GO Slim")
lengths(sets)
#> GO Slim 
#>      69 
attr(sets, "versions")
#> $species
#> [1] "Homo sapiens"
#> 
#> $annotation
#> [1] "org.Hs.eg.db 3.23.1"
#> 
#> $go_slim
#> [1] "go/releases/2026-07-26/subsets/goslim_generic.owl"
#> 
# }
```
