# Removed: Random Sub-Sampling Variant of the SDAR-Algorithm

`sdar_lazy()` was removed in version 0.10.0. It only gave an estimate
for the fit range. Use
[`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
instead, which is faster and gives reproducible results, or
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md),
which evaluates all possible windows.

To reproduce previous evaluations, install version 0.9.0, e.g. by
`remotes::install_github("soylentOrange/sdarr@v0.9.0")`.

## Usage

``` r
sdar_lazy(...)
```

## Arguments

- ...:

  Not used.

## Value

No value, an error is given.
