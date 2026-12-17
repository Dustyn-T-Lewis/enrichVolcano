# Read a study from a workbook or a folder of CSV files

A study is up to five tables, linked by name:

- `da_results` (required): differential-abundance results in any format
  [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
  reads, with a contrast column.

- `matrix`: one row per protein; the first column holds the protein IDs
  and every other column is a sample.

- `samples`: `sample` and `group`, optionally `subject` for repeated
  measures, plus any covariate columns.

- `contrasts`: `name` and `expression`, arithmetic on group names such
  as `Post - Pre` or `(B_Post - B_Pre) - (A_Post - A_Pre)`. An optional
  `trait` column names a numeric column of `samples`; that row then
  contrasts the groups' slopes on the trait instead of their means (see
  [`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)).
  Leave it blank for a group contrast.

- `weights` (optional): precision weights shaped like `matrix`.

## Usage

``` r
read_study(path, species = "Homo sapiens")
```

## Arguments

- path:

  An `.xlsx` workbook with sheets named as above, or a folder of
  `<sheet>.csv` or `<sheet>.csv.gz` files.

- species:

  Passed to
  [`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md)
  for the gene-symbol lookup.

## Value

A list of class `enrichVolcano_study` with `da`, `matrix`, `samples`,
`contrasts` and `weights` (absent parts are `NULL`).

## Details

`da_results` alone is enough for fgsea and the figures; fry and camera
also need `matrix`, `samples` and `contrasts`. Every link is checked by
name: matrix columns against `samples$sample`, contrast expressions
against `samples$group`, `da_results` contrasts against
`contrasts$name`, and `weights` against `matrix`. Group names must be
syntactic (letters, digits, `.` and `_`), because `-` inside a name
would read as subtraction.

## See also

Other inputs:
[`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md),
[`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md),
[`read_example()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/read_example.md)

## Examples

``` r
mito <- read_study(system.file("extdata", "studies", "mito", package = "enrichVolcano"),
  species = "Rattus norvegicus"
)
#> 4355 of 4806 accessions mapped to Rattus norvegicus symbols.
head(mito$da)
#>      protein      gene contrast      logFC         t        p     padj
#> 1 A0A096MIV5     Abcf2  CTLvPHE -0.0200902 -0.472788 0.641002 0.933687
#> 2 A0A096MJA9      Asph  CTLvPHE -0.0396614 -1.031220 0.313598 0.840983
#> 3 A0A096MJE3     Gspt2  CTLvPHE  0.3072990  1.430070 0.166691 0.765742
#> 4 A0A096MJL4      Tlk1  CTLvPHE         NA        NA       NA       NA
#> 5 A0A096MJM8     Las1l  CTLvPHE  0.1155680  0.376833 0.710936 0.942120
#> 6 A0A096MJX5 C3h9orf78  CTLvPHE -0.0595778 -0.416114 0.684069 0.938393
#>   abundance      rank rank_stat pi_score
#> 1   23.9249 -0.472788         t 0.991105
#> 2   23.0641 -1.031220         t 0.955049
#> 3   22.9291  1.430070         t 0.576626
#> 4   14.5856        NA         t       NA
#> 5   17.4351  0.376833         t 0.961339
#> 6   18.5978 -0.416114         t 0.977632
```
