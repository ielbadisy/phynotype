phynotype
================

<img src="man/figures/logo.png" align="right" height="139" alt="phynotype hex logo: a bunch of grapes" />

`phynotype` is an R package for clustering workflows, consensus
meta-clustering, validation, exploration, prediction, and plotting.

## Installation

Install the released version from CRAN:

``` r
install.packages("phynotype")
```

Or install the development version from GitHub:

``` r
# install.packages("pak")
pak::pkg_install("ielbadisy/phynotype")
```

## Quick start

``` r
library(phynotype)

fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
fit
#> <cluster_fit>
#>   Method: kmeans
#>   Observations: 150
#>   Clusters: 3
summary(fit)
#> Cluster fit summary
#>   Method: kmeans
#>   Observations: 150
#>   Clusters: 3
#>   Sizes: 1=62, 2=38, 3=50
```

Note: the `survival` package also exports `cluster()`. If both packages
are attached, the one attached last masks the other, so in scripts that
use both, call `phynotype::cluster()` explicitly.

For mixed data, a Gower dissimilarity can be clustered with PAM
directly:

``` r
fit_gpam <- cluster(mixeddistance(iris), method = "pam", k = 3)
table(clusters(fit_gpam), iris$Species)
#>    
#>     setosa versicolor virginica
#>   1     50          0         0
#>   2      0         50         0
#>   3      0          0        50
```

## API accessors

The main objects expose a common accessor API, so downstream code does
not need to inspect object internals.

``` r
methodused(fit)
#> [1] "kmeans"
nclusters(fit)
#> [1] 3
data.frame(cluster = names(sizes(fit)), size = unname(sizes(fit)))
#>   cluster size
#> 1       1   62
#> 2       2   38
#> 3       3   50
head(clusters(fit))
#> [1] 3 3 3 3 3 3
centers(fit)
#>   Sepal.Length Sepal.Width Petal.Length Petal.Width
#> 1      0.05828    -0.30890       0.6355      0.2345
#> 2      1.00700     0.01635       1.9840      0.8717
#> 3     -0.83730     0.37070      -2.2960     -0.9533
```

## Meta-clustering

``` r
mfit <- metacluster(
  iris[, 1:4],
  methods = c("kmeans", "pam", "hclust"),
  k = 2:5,
  consensus = "coassoc",
  seed = 1
)

mfit
#> <metacluster_fit>
#>   Methods: kmeans, pam, hclust
#>   Candidate fits: 12
#>   Final clusters: 4
summary(mfit)
#> Meta-cluster summary
#>   Methods: kmeans, pam, hclust
#>   Candidate fits: 12
#>   Final clusters: 4
#>   Sizes: 1=50, 2=37, 3=28, 4=35
```

Inspect the candidate solutions, consensus selection, and co-association
matrix:

``` r
head(mfit$candidate_table)
#>   candidate method k n_clusters
#> 1         1 kmeans 2          2
#> 2         2 kmeans 3          3
#> 3         3 kmeans 4          4
#> 4         4 kmeans 5          5
#> 5         5    pam 2          2
#> 6         6    pam 3          3
mfit$selection_summary
#>   k mean_ari silhouette min_size eligible
#> 1 2   0.5626     0.6567       50     TRUE
#> 2 3   0.7058     0.7659       28     TRUE
#> 3 4   0.7143     0.8603       28     TRUE
#> 4 5   0.6958     0.9076       12     TRUE
mfit$stability_summary
#>                         metric mean_agreement min_agreement max_agreement
#> 1 pairwise_partition_agreement         0.8186        0.6761             1
round(mfit$coassoc_matrix[1:6, 1:6], 2)
#>      [,1] [,2] [,3] [,4] [,5] [,6]
#> [1,] 1.00 1.00 1.00 1.00 1.00 0.92
#> [2,] 1.00 1.00 1.00 1.00 1.00 0.92
#> [3,] 1.00 1.00 1.00 1.00 1.00 0.92
#> [4,] 1.00 1.00 1.00 1.00 1.00 0.92
#> [5,] 1.00 1.00 1.00 1.00 1.00 0.92
#> [6,] 0.92 0.92 0.92 0.92 0.92 1.00
```

## Validation

``` r
validate(fit)
#> <cluster_validation>
#>   Object type: cluster_fit
#>   Metrics: 6
#>             metric   value               scale        direction
#>         silhouette  0.5528             -1 to 1 higher is better
#>  calinski_harabasz   561.6 positive, unbounded higher is better
#>     davies_bouldin   0.662 positive, unbounded  lower is better
#>       total_within   78.85 positive, unbounded  lower is better
#>      bootstrap_ari   0.966           at most 1 higher is better
#>   bootstrap_ari_sd 0.04152           0 or more  lower is better
validate(mfit)
#> <cluster_validation>
#>   Object type: metacluster_fit
#>   Metrics: 4
#>                        metric  value               scale        direction
#>                    silhouette 0.4945             -1 to 1 higher is better
#>             calinski_harabasz  523.1 positive, unbounded higher is better
#>                davies_bouldin  0.793 positive, unbounded  lower is better
#>  pairwise_partition_agreement 0.8186              0 to 1 higher is better
validate(iris[, 1:4], method = "kmeans", k = 2:6, seed = 1)
#> <cluster_validation>
#>   Object type: validation_grid
#>   Metrics: 30
#>             metric   value               scale        direction k
#>         silhouette   0.681             -1 to 1 higher is better 2
#>  calinski_harabasz   513.9 positive, unbounded higher is better 2
#>     davies_bouldin  0.4043 positive, unbounded  lower is better 2
#>       total_within   152.3 positive, unbounded  lower is better 2
#>      bootstrap_ari  0.9957           at most 1 higher is better 2
#>   bootstrap_ari_sd 0.01359           0 or more  lower is better 2
#>         silhouette  0.5528             -1 to 1 higher is better 3
#>  calinski_harabasz   561.6 positive, unbounded higher is better 3
#>     davies_bouldin   0.662 positive, unbounded  lower is better 3
#>       total_within   78.85 positive, unbounded  lower is better 3
#>      bootstrap_ari   0.966           at most 1 higher is better 3
#>   bootstrap_ari_sd 0.04152           0 or more  lower is better 3
#>         silhouette  0.4981             -1 to 1 higher is better 4
#>  calinski_harabasz   530.8 positive, unbounded higher is better 4
#>     davies_bouldin  0.7803 positive, unbounded  lower is better 4
#>       total_within   57.23 positive, unbounded  lower is better 4
#>      bootstrap_ari   0.902           at most 1 higher is better 4
#>   bootstrap_ari_sd 0.09089           0 or more  lower is better 4
#>         silhouette  0.4912             -1 to 1 higher is better 5
#>  calinski_harabasz   495.4 positive, unbounded higher is better 5
#>     davies_bouldin   0.816 positive, unbounded  lower is better 5
#>       total_within   46.46 positive, unbounded  lower is better 5
#>      bootstrap_ari   0.914           at most 1 higher is better 5
#>   bootstrap_ari_sd  0.1148           0 or more  lower is better 5
#>         silhouette  0.3648             -1 to 1 higher is better 6
#>  calinski_harabasz   473.9 positive, unbounded higher is better 6
#>     davies_bouldin  0.9142 positive, unbounded  lower is better 6
#>       total_within   39.04 positive, unbounded  lower is better 6
#>      bootstrap_ari  0.8594           at most 1 higher is better 6
#>   bootstrap_ari_sd  0.1247           0 or more  lower is better 6
```

## Exploration

``` r
exp <- explore(fit)
exp
#> <cluster_explore>
#>   Rows in feature summary: 12
head(exp$feature_summary)
#>   cluster      feature  mean     sd median min max
#> 1       1 Sepal.Length 5.902 0.4664    5.9 4.9 7.0
#> 2       1  Sepal.Width 2.748 0.2963    2.8 2.0 3.4
#> 3       1 Petal.Length 4.394 0.5089    4.5 3.0 5.1
#> 4       1  Petal.Width 1.434 0.2975    1.4 1.0 2.4
#> 5       2 Sepal.Length 6.850 0.4942    6.7 6.1 7.9
#> 6       2  Sepal.Width 3.074 0.2901    3.0 2.5 3.8
```

## Plotting

``` r
plotclusters(fit)
```

![](README_files/figure-gfm/plot-clusters-1.png)<!-- -->

``` r
plotsilhouette(fit)
```

![](README_files/figure-gfm/plot-silhouette-1.png)<!-- -->

``` r
plotconsensus(mfit)
```

![](README_files/figure-gfm/plot-consensus-1.png)<!-- -->

``` r
plotcoassoc(mfit)
```

![](README_files/figure-gfm/plot-coassoc-1.png)<!-- -->

``` r
plotfeatureprofiles(explore(fit))
```

![](README_files/figure-gfm/plot-feature-profiles-1.png)<!-- -->

``` r
plotclustersizes(fit)
```

![](README_files/figure-gfm/plot-cluster-sizes-1.png)<!-- -->

``` r
plotbiplot(fit)
```

![](README_files/figure-gfm/plot-biplot-1.png)<!-- -->

## Prediction

``` r
pred <- predict(fit, iris[1:10, 1:4])
pred
#> <cluster_prediction>
#>   Method: kmeans
#>   Predictions: 10
data.frame(
  observation = seq_along(pred$clusters),
  cluster = pred$clusters
)
#>    observation cluster
#> 1            1       3
#> 2            2       3
#> 3            3       3
#> 4            4       3
#> 5            5       3
#> 6            6       3
#> 7            7       3
#> 8            8       3
#> 9            9       3
#> 10          10       3
```

## Interpretability

`interpret()` is one entry point: pick the question with `type`
(`"map"`, `"switch"`, `"lime"`, `"certainty"`, `"importance"`,
`"uncertainty"`). The functions below can also be called directly.

``` r
interpret(fit, iris[51, 1:4], type = "switch")
#> <switch_points>
#>   Observations: 1
#>   Features: 4
#>  observation      feature from to observed switch_value  change change_sd
#>            1 Petal.Length    1  2      4.7        4.726 0.02569   0.01455
#>            1 Sepal.Length    1  2      7.0        7.037 0.03653   0.04411
#>            1  Petal.Width    1  2      1.4        1.454 0.05437   0.07132
#>            1  Sepal.Width    1  2      3.2        3.306 0.10650   0.24430
```

Global permutation importance estimates which features the fitted
clustering rule relies on most.

``` r
imp <- featureimportance(fit, n_repeats = 3, seed = 1)
imp
#> <feature_importance>
#>   Metric: instability
#>   Features: 4
#>   Repeats: 3
imp$summary
#>        feature importance std_error n_repeats
#> 1 Petal.Length    0.53330  0.007698         3
#> 2 Sepal.Length    0.08222  0.005879         3
#> 3  Petal.Width    0.04667  0.013880         3
#> 4  Sepal.Width    0.01111  0.005879         3
```

``` r
plot(imp)
```

![](README_files/figure-gfm/plot-feature-importance-1.png)<!-- -->

The same result by cluster shows which features hold each cluster
together.

``` r
plot(imp, type = "cluster")
```

![](README_files/figure-gfm/plot-importance-cluster-1.png)<!-- -->

Ceteris paribus profiles show where an observation would change cluster
when one feature varies and the others are held fixed. The plot is a
cluster map: each bar is one feature, the color is the cluster at each
value, the triangle is the observation now, and the sentence gives the
closest move.

``` r
cp <- ceterisparibus(fit, iris[51, 1:4])

cp
#> <ceteris_paribus>
#>   Target: cluster
#>   Profiles: 404
head(cp$profiles)
#>   observation      feature feature_value  target cluster value observed_value
#> 1           1 Sepal.Length         4.300 cluster       1     1              7
#> 2           1 Sepal.Length         4.336 cluster       1     1              7
#> 3           1 Sepal.Length         4.372 cluster       1     1              7
#> 4           1 Sepal.Length         4.408 cluster       1     1              7
#> 5           1 Sepal.Length         4.444 cluster       1     1              7
#> 6           1 Sepal.Length         4.480 cluster       1     1              7
#>   baseline_value baseline_cluster
#> 1              1                1
#> 2              1                1
#> 3              1                1
#> 4              1                1
#> 5              1                1
#> 6              1                1
```

``` r
plot(cp)
```

![](README_files/figure-gfm/plot-ceteris-paribus-1.png)<!-- -->

Switch points give the smallest change in one feature that moves an
observation to another cluster.

``` r
sw <- switchpoints(fit, iris[c(1, 51, 101), 1:4])
sw
#> <switch_points>
#>   Observations: 3
#>   Features: 4
#>  observation      feature from to observed switch_value   change change_sd
#>            1 Petal.Length    3  1      1.4        3.391  1.99100   1.12800
#>            1 Sepal.Length    3 NA      5.1           NA       NA        NA
#>            1  Sepal.Width    3 NA      3.5           NA       NA        NA
#>            1  Petal.Width    3 NA      0.2           NA       NA        NA
#>            2 Petal.Length    1  2      4.7        4.726  0.02569   0.01455
#>            2 Sepal.Length    1  2      7.0        7.037  0.03653   0.04411
#>            2  Petal.Width    1  2      1.4        1.454  0.05437   0.07132
#>            2  Sepal.Width    1  2      3.2        3.306  0.10650   0.24430
#>            3 Petal.Length    2  1      6.0        4.674 -1.32600  -0.75110
#>            3 Sepal.Length    2  1      6.3        4.415 -1.88500  -2.27700
#>            3  Sepal.Width    2 NA      3.3           NA       NA        NA
#>            3  Petal.Width    2 NA      2.5           NA       NA        NA
```

``` r
plot(sw)
```

![](README_files/figure-gfm/plot-switch-points-1.png)<!-- -->

Assignment certainty flags observations that are close to another
cluster.

``` r
cert <- certainty(fit)
head(cert[order(cert$gap), ])
#>     observation cluster alternative     gap    basis borderline
#> 51           51       1           2 0.02225 distance       TRUE
#> 115         115       1           2 0.07733 distance       TRUE
#> 135         135       2           1 0.08990 distance       TRUE
#> 53           53       2           1 0.13290 distance      FALSE
#> 99           99       1           3 0.16600 distance      FALSE
#> 77           77       1           2 0.16950 distance      FALSE
```

``` r
plot(cert)
```

![](README_files/figure-gfm/plot-certainty-1.png)<!-- -->

Allocation uncertainty refits the clustering on bootstrap resamples. It
gives each observation’s probability of staying in its cluster, the
stability of each cluster (Jaccard, Hennig 2007), and intervals for
cluster sizes and means.

``` r
unc <- uncertainty(fit, n_boot = 200, seed = 1)
unc
#> Allocation uncertainty: kmeans with 200 bootstrap resamples 
#> 
#> Observations: 133 secure (>= 90% in their cluster), 16 uncertain, 1 unstable (< 50%)
#> Agreement with the original clusters (ARI): 0.93 [0.64, 1.00]
#> 
#>  cluster size           jaccard           dissolved verdict      
#>  1       41% [27%, 49%] 0.93 [0.59, 1.00] 0%        highly stable
#>  2       25% [19%, 40%] 0.91 [0.58, 1.00] 1%        highly stable
#>  3       33% [26%, 41%] 1.00 [1.00, 1.00] 0%        highly stable
#> 
#> Intervals: 95%. Cluster means with intervals: $profiles. Per observation: $allocation.
```

``` r
plot(unc)
```

![](README_files/figure-gfm/plot-uncertainty-1.png)<!-- -->

``` r
plot(unc, type = "profiles")
```

![](README_files/figure-gfm/plot-uncertainty-profiles-1.png)<!-- -->

LIME-style explanations fit local surrogate models around selected
observations. The plot shows which features pull each observation into
its cluster, with a trust grade from the local R2.

``` r
lx <- limeexplain(
  fit,
  iris[c(1, 51), 1:4],
  n_features = 3,
  n_permutations = 200,
  seed = 1
)

lx
#> <lime_explanation>
#>   Target: cluster
#>   Observations: 2
#>   Effects: 6
lx$explanations
#>   observation cluster  target      feature estimate absolute_effect direction
#> 1           1       3 cluster Petal.Length -0.19060         0.19060  negative
#> 2           1       3 cluster  Petal.Width -0.05883         0.05883  negative
#> 3           1       3 cluster Sepal.Length -0.03628         0.03628  negative
#> 4           2       1 cluster Petal.Length -0.41900         0.41900  negative
#> 5           2       1 cluster Sepal.Length -0.11520         0.11520  negative
#> 6           2       1 cluster  Petal.Width -0.11070         0.11070  negative
#>   rank r_squared
#> 1    1    0.3242
#> 2    2    0.3242
#> 3    3    0.3242
#> 4    1    0.4580
#> 5    2    0.4580
#> 6    3    0.4580
```

``` r
plot(lx)
```

![](README_files/figure-gfm/plot-lime-explain-1.png)<!-- -->

## Citation

To cite `phynotype` in publications, use:

``` r
citation("phynotype")
#> To cite phynotype in publications, use:
#> 
#>   El Badisy I (2026). _phynotype: Clustering and Consensus
#>   Meta-Clustering_. R package version 0.6.4.9000,
#>   <https://CRAN.R-project.org/package=phynotype>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Manual{,
#>     title = {phynotype: Clustering and Consensus Meta-Clustering},
#>     author = {Imad {El Badisy}},
#>     year = {2026},
#>     note = {R package version 0.6.4.9000},
#>     url = {https://CRAN.R-project.org/package=phynotype},
#>   }
```
