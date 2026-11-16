
<!-- README.md is generated from README.Rmd. Please edit that file -->

# metaConvert

[![Lifecycle:
stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![CRAN
status](https://www.r-pkg.org/badges/version/metaConvert)](https://CRAN.R-project.org/package=metaConvert)
[![License: GPL
(\>=3)](https://img.shields.io/badge/license-GPL%20%28%3E%3D3%29-red.svg)](https://www.gnu.org/licenses/gpl-3.0.html)
<br> [![Monthly
downloads](https://cranlogs.r-pkg.org/badges/metaConvert)](https://cran.r-project.org/package=metaConvert)
[![Total
downloads](https://cranlogs.r-pkg.org/badges/grand-total/metaConvert)](https://cran.r-project.org/package=metaConvert)

## Web application

If you are not familiar with R, the core features of this package are
available in your web browser at
[metaConvert.org](https://metaConvert.org/).

## Introduction

metaConvert computes effect sizes from the summary statistics reported
in primary studies. It estimates 23 effect size measures from a dataset
in the package's wide format. It is also the official implementation of
metaDETECT, a framework of automated checks that aims to limit errors in
data extraction and effect size computation for meta-analyses. Other
functions remove the dependency between several effect sizes or identify
the differences between two datasets.

The package is designed for systematic reviews with meta-analysis, but
it can be useful to any researcher who needs an effect size.

## Installation

You can install the released version of metaConvert from
[CRAN](https://CRAN.R-project.org) with:

``` r
install.packages("metaConvert")
```

## Getting started

``` r
library(metaConvert)
# the columns that can estimate a Hedges' g, with a description of each
data_extraction_sheet(measure = "g", extension = "data.frame")
# compute Hedges' g on the example dataset, then keep one estimate per row
res <- convert_df(df.haza, measure = "g")
summary(res)
```

## Citation

The metaConvert package was written by Corentin J Gosling, Samuele
Cortese, Marco Solmi, Belen Haza, Eduard Vieta, Richard Delorme, Paolo
Fusar-Poli and Joaquim Radua. It is licensed under the GNU General
Public License. <br>metaConvert is free to use. If you use it, please
cite our work. <br><br> Citation: <em>Gosling CJ, Cortese S, Solmi
M, et al. metaConvert: an automatic suite for estimation of 11 different
effect size measures and flexible conversion across them. Research
Synthesis Methods. 2025;16(3):575-586.
<doi:10.1017/rsm.2025.11></em><br><br> To obtain a bibtex version of
this citation in R, type

``` r
citation(package = "metaConvert")
```
