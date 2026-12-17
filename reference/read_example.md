# Example studies shipped with the package

Two proteomics studies from one lab, prepared as
[`read_study()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/read_study.md)
inputs. `yvo` is a full study with its limpa matrix, precision weights,
sample sheet and contrasts, so every test in
[`run_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/run_enrichment.md)
runs on it. `mito` is a DA table alone, in rat, for fgsea and the
figures. Call with no name to list them.

## Usage

``` r
read_example(name = NULL)
```

## Arguments

- name:

  A study name, or `NULL` to list them.

## Value

The study, as
[`read_study()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/read_study.md)
returns it, with its index row in `info`; or the index as a data frame.

## Traits in `yvo`

The sample sheet carries two traits per participant, as z-scores: the
change in vastus lateralis thickness over training
(`vl_thickness_change`) and the change in type II fibre cross-sectional
area (`type2_fcsa_change`, not measured in nine participants).
`Training_x_VL` and `Training_x_fCSA` contrast the training response,
averaged over the two age groups, on each trait. Their DA rows were
fitted with limma on the shipped matrix and weights, blocking on
subject; the four group contrasts are the study's own limpa results.

## See also

Other inputs:
[`as_da()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_da.md),
[`as_enrichment()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/as_enrichment.md),
[`read_study()`](https://Dustyn-T-Lewis.github.io/enrichVolcano/reference/read_study.md)

## Examples

``` r
read_example()
#>   name           species
#> 1  yvo      Homo sapiens
#> 2 mito Rattus norvegicus
#>                                                           description
#> 1       Human muscle, young and old, before and after training; limpa
#> 2 Rat cardiomyoblasts, stressor by mitochondrial transplant; proteoDA
```
