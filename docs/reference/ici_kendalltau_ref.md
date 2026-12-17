# Information-content-informed kendall tau

Given a data-matrix, computes the information-content-informed (ICI)
Kendall-tau-b between all samples.

## Usage

``` r
ici_kendalltau_ref(
  data_matrix,
  global_na = c(NA, Inf, 0),
  zero_value = 0,
  perspective = "global",
  scale_max = TRUE,
  diag_good = TRUE,
  progress = FALSE
)
```

## Arguments

- data_matrix:

  samples are columns, features are rows

- global_na:

  what values should be treated as missing (NA)?

- zero_value:

  what is the actual zero value?

- perspective:

  how to treat missing data in denominator and ties, see details

- scale_max:

  should everything be scaled compared to the maximum correlation?

- diag_good:

  should the diagonal entries reflect how many entries in the sample
  were "good"?

- progress:

  should progress be displayed.

## Value

numeric

## Details

For more details, see the ICI-Kendall-tau vignette:
[`vignette("ici-kendalltau", package = "ICIKendallTau")`](https://moseleybioinformaticslab.github.io/ICIKendallTau/doc/ici-kendalltau.md)
