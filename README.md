# mlfmm

Multilevel factor mixture models in R, without external software.

`mlfmm` fits factor mixture models to clustered data, such as students within
schools, by maximum likelihood. It covers the three kinds of construct of the
tutorial by Cao, Wang, and Kim (2025):

| Construct | Latent classes | Arguments of `mlfmm()` |
| --- | --- | --- |
| Within level (`construct = "within"`) | Classes of individuals that differ in the within-level factor mean. The clusters differ in the proportions of these classes, either as classes of clusters or through random class logits. | `n_cw`, and `n_cb_prop` or `approach = "parametric"` |
| Between level (`construct = "between"`) | Classes of clusters that differ in the between-level factor mean. | `n_cb_mean` |
| Both levels (`construct = "both"`) | Classes of individuals and classes of clusters that differ in the factor mean of their level. The clusters may also differ in the proportions of the classes of individuals. | `n_cw`, `n_cb_mean`, and `n_cb_prop` or `approach = "parametric"` |

A Shiny application built on the package leads through an analysis in five
steps, for users who do not write R code.

The package is written in plain R and needs no compiler. This is a
development version (0.0.0.9000).

## Installation

```r
install.packages("remotes")
remotes::install_github("cahitgs/mlfmm")

# for the application
install.packages(c("shiny", "bslib"))
```

Reading Excel and SPSS files in the application also needs `readxl` and
`haven`.

## The application

```r
library(mlfmm)
mlfmm_app()
```

The application opens in the web browser and runs on your own computer; the
data do not leave it. It has five steps:

1. **Data.** Select one of three simulated example data sets or upload a file
   (csv, text, Excel, SPSS, or R), and choose the cluster column and the item
   columns.
2. **Model.** Say whose property the items measure (the individuals, the
   clusters, or both) and how many groups are to be tried at most. The
   application lists the models that follow from the answers.
3. **Estimate.** The models are estimated one after another, each from many
   sets of random starting values.
4. **Results.** A table compares the models. One model at a time is shown with
   a plot of its groups, its estimates, and the classification of the
   clusters.
5. **Report.** Download the results and the R code that fits the inspected
   model without the application.

## In R

```r
library(mlfmm)

# simulated data: 100 clusters of 20 individuals, five items
sim <- simulate_mlfmm(n_clusters = 100, cluster_size = 20, n_items = 5,
                      seed = 1)

# two classes of individuals, two classes of clusters
fit <- mlfmm(sim, items = paste0("y", 1:5), cluster = "cluster",
             construct = "within", n_cw = 2, n_cb_prop = 2, seed = 1)
fit            # short summary
summary(fit)   # all estimates with standard errors

# several models side by side
fit1 <- mlfmm(sim, items = paste0("y", 1:5), cluster = "cluster",
              construct = "within", n_cw = 2, seed = 1)
mlfmm_compare(fit1, fit)
```

## What the output reports

- How many of the starts that were run to convergence reached the best
  log-likelihood. If it was reached only once, increase `starts`.
- Parameters that ended on the boundary of the parameter space.
- The accuracy of the numerical integration: the log-likelihood is recomputed
  with about twice as many quadrature points, and a warning is given when it
  changes by more than 0.01.
- AIC, AIC3, BIC, and the sample-size adjusted BIC (the last two also with the
  number of clusters as the sample size), and the entropy for all class
  variables jointly and for each of them.

## Scope

Items are treated as continuous, there is one factor at each level, and the
classes differ in their factor means only. Missing item responses are handled
by full-information maximum likelihood. Covariates of class membership,
sampling weights, and likelihood-ratio tests for the number of classes are not
available. Models that combine a between-level factor with within-level
classes need numerical integration in plain R code and can take minutes.

## Agreement with Mplus

Every model type was compared with Mplus 9.1.1 or with an exact computation:
log-likelihoods, estimates, and robust standard errors. The log-likelihoods of
the two programs differ by 0.003 or less for 16 of 19 models; the three larger
differences come from a lower bound for variances in Mplus, from the accuracy
of numerical integration, and from a nearly flat likelihood. A paper that
documents the comparison is in preparation.

Part of the test suite repeats these comparisons. Those tests read data files
and Mplus outputs that are not part of this repository, and they are skipped
when the files are not found (see `tests/testthat/helper.R`).

## Reference

Cao, C., Wang, Y., & Kim, E. (2025). Multilevel factor mixture modeling: A
tutorial for multilevel constructs. *Structural Equation Modeling: A
Multidisciplinary Journal, 32*(1), 155–171.
<https://doi.org/10.1080/10705511.2024.2332257>

## License

GPL (>= 3). The application includes the fonts Atkinson Hyperlegible and Zilla
Slab under the SIL Open Font License (see `inst/shiny/mlfmm/www/fonts`).
