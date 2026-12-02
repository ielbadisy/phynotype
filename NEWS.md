# phynotype 0.6.4.9000

* KMM is now latent by default (`model = "latent"`): the latent-class version of k-prototypes, the parsimonious mixture `[pk, Ej, L, B]` of MIXMOD (Biernacki et al., 2006), fitted by EM or classification EM (`algo`) in C++ with k-means++ starts. Missing values are handled exactly: each observation's likelihood uses its observed values only, and a row with nothing observed gets the cluster proportions. The fit returns posterior memberships (used by `predict()`, `certainty()` and the interpretation tools), parameters, log-likelihood, BIC and ICL. On complete data it finds the same partitions as Rmixmod. In a discovery simulation (8 scenarios, 30 replicates, oracle ARI about 0.8) it was best or tied best everywhere, and with 30% of values missing at random it beat Rmixmod after `mice` imputation by 0.13 ARI.
* The distance versions of KMM are kept: `model = "adaptive"` (below) and `model = "fixed"`. The development-version argument `weights` is replaced by `model`.
* Adaptive KMM (`model = "adaptive"`): at every iteration each variable is weighted by how well the current partition separates it, `[total / (pooled within + total / 4)]^(1/2)` of its dispersion (variance, or Gini impurity for categorical variables), so a weight lies between 0.89 and 2 times its base; starts are compared by the matching criterion. Noise variables count less and informative ones more, with no change of units. The final weights are returned in `fitted_object$weights`. `model = "fixed"` gives the classical distance. `engine = "r"` reproduces the results of phynotype 0.6.4 exactly (same clusters for the same seed); median and trimmed centres use it.
* KMM runs in C++ (Rcpp): the whole Lloyd loop, with an exact early exit on complete data. A fit on the heart failure data takes 0.003 s (1.2 s before); n = 2,000 takes 0.04 s (35 s before) and n = 100,000 takes 2.3 s. `uncertainty()` with 200 resamples on the heart failure data runs in 1 s.
* Simulation benchmark (11 mixed-data scenarios, 100 replicates, numeric variables in arbitrary units): adaptive KMM has the highest mean ARI (0.946), ahead of the previous KMM (0.942), K-Prototypes on standardised data (0.941), Gower + PAM (0.866) and K-Prototypes on raw data (0.733). It gains most with noise variables (0.952 vs 0.915) and loses slightly with strongly imbalanced clusters (0.968 vs 0.976) and weak separation (0.724 vs 0.732). It is 50 to 130 times faster than K-Prototypes.
* New `interpret(object, new_data, type)`: one entry point that picks the interpretation tool by the question it answers (`"map"`, `"switch"`, `"lime"`, `"certainty"`, `"importance"`, `"uncertainty"`) and passes further arguments on. The underlying functions are unchanged.
* `uncertainty()` accepts `metacluster()` fits: each resample reruns the ensemble and cuts the consensus tree at the original number of clusters; allocation probabilities use the resamples that contain each observation. In the allocation plot, each observation's own cluster is now at the bottom of its bar.
* `validate()` now fills the `scale` and `direction` columns for every metric (`ari`, `nmi`, `bootstrap_ari`, `bootstrap_ari_sd`, `pairwise_partition_agreement` were `NA`). The scale of `bootstrap_ari` is now "at most 1", since the ARI can be negative.
* `ceterisparibus()` gains `n_boot`, `level`, and `seed`: with `n_boot > 0`, each continuous border gets a bootstrap percentile interval (`lower`, `upper`) and the share of resamples that have it (`present`). The cluster map draws each interval as a dashed band, writes it in brackets in the sentence, and marks an observation that sits inside a band ("inside band").
* New `uncertainty()` measures allocation uncertainty by resampling (bootstrap by default, or 80% subsamples). It refits the clustering with the same settings, matches refit clusters to the original ones, and returns each observation's allocation probabilities with a verdict (secure, uncertain, unstable), each cluster's Jaccard stability (Hennig, 2007) with its dissolution rate, and nonparametric percentile intervals for cluster sizes and means. `plot()` draws the allocation bars (default), the cluster stability zones (`type = "stability"`), or a forest plot of cluster means (`type = "profiles"`). Results do not depend on `parallel`. Stability values agree with `fpc::clusterboot()` on the same resampling scheme.
* Plots answer a question. Each title asks it, and the subtitle answers it from the data where it can (for example, the largest and smallest cluster, the best-fitting cluster, or the feature that reassigns the most observations).
* `plot()` for `ceterisparibus()` results now draws a cluster map by default: one bar per feature, colored by the cluster at each value, with the observed value, the exact borders, and a sentence giving the closest move. Bars are sorted from the easiest move, and the color fades near a border. The score curves remain available with `style = "profiles"`. `ceterisparibus()` returns the borders in a new `borders` component.
* `plot()` for `limeexplain()` results now draws a tug of war: features that keep the observation in its cluster on the right, features that move it out on the left, with a trust grade from the local R2 (faded bars when weak). The signed bars remain available with `style = "bars"`.
* `certainty()` returns a `cluster_certainty` data frame with a `plot()` method: each observation placed by its gap to the closest other cluster, with the borderline zone and counts per cluster.
* New `switchpoints()` (with `print()` and `plot()` methods): for each observation and feature, the smallest change of that feature alone that moves the observation to another cluster, in original units and in SD, or no switch within the observed range.
* New `certainty()`: for each observation, the closest alternative cluster and the gap between it and the assigned cluster, with a flag for borderline observations. The gap is the relative distance difference (posterior difference for GMM), so it does not depend on the score bandwidth.
* `featureimportance()` returns `by_cluster`, the share of each cluster's observations reassigned when a feature is permuted; `plot(x, type = "cluster")` draws it.
* Bug fix: `predict()` broke near-ties between clusters at random (`max.col()` treats values within a relative tolerance of 1e-5 as tied), so the same point next to a boundary could change cluster between calls, and the call used the random number generator. Prediction now always takes the closest cluster (the first one for exact ties). This affects k-means, PAM, hierarchical, k-prototypes, and the DBSCAN fallback.
* Bug fix: `featureimportance()` with `metric = "silhouette"` or `"total_within"` now uses the centered and scaled data of the fit; it used the raw data, so the importances of scaled fits change.
* Bug fix: the ceteris paribus plot with `target = "cluster"` broke each profile at every change of cluster, so the switches were not visible. The plot is redesigned: the color of the band is the assigned cluster, and `target = "score"` shows the score of every cluster, with one row of panels per observation. Numeric features keep a numeric axis when other features are categorical. The plotted values are in the new `scores` component.
* The score bandwidth (`extras$score_sigma`) is now the median training distance to the nearest center, not to all centers, which made the scores nearly flat. It changes `target = "score"` results in `ceterisparibus()` and `limeexplain()`. Scores are sharper, but they are not calibrated probabilities. They are now computed relative to the nearest center, so rows far from every center no longer get a score of 0 for all clusters.
* `ceterisparibus()` now uses 101 grid values by default (was 25), and only features with at most 10 distinct values use their observed values as the grid (was up to `grid_size`).
* `limeexplain()` returns the weighted R2 of each local surrogate (`r_squared`). Its plot names the explained cluster, shows the R2, and sorts the effects in each panel.
* `plotfeatureprofiles()` is now a heatmap: the color is the standardized mean, and the text is the mean in original units (or the percentage for a category). `explore()` returns these values in `profile_table`.
* `plotdendrogram()` shows the clusters as colored boxes and the cut as a dashed line, hides leaf labels above 50 observations, and now passes `...` to `plot()`.
* `plotsilhouette()` shows the overall and per-cluster means, and leaves out DBSCAN noise points.
* Every cluster plot shows DBSCAN noise (label 0) in grey as "Noise". `plotclusters()` and `plotconsensus()` label the clusters and give the percentage of variance on PCA, FAMD, and MCA axes. `plotclustersizes()` shows counts and percentages. The importance plot is sorted, with standard errors. `plotbiplot()` uses color only above six clusters (points beyond the sixth shape were dropped), has a darker low end for `"cos2"`, and keeps all labels apart. The discrete palette has 12 distinct colors.
* `validate()` now honours `scale = TRUE`: internal metrics are computed on the scaled data the fit used, and bootstrap refits are scaled the same way (previously both used the raw data). Metric values change for scaled fits. `plotsilhouette()` uses the same basis.
* Soft cluster scores for distance-based methods (used by `ceterisparibus()`, `limeexplain()` and `featureimportance()` with `target = "score"`) now use a bandwidth fixed at fit time (median training distance to the centers, stored in `extras$score_sigma`). Previously the bandwidth was the median distance of the rows in the current call, so a row's score depended on the other rows scored with it. Score values change.
* `plotdendrogram()` now works on `"agnes"` fits (it uses the `hclust` copy stored in `extras$hclust`).
* `centers()` for `"gmm"` fits now returns a K x p matrix (one row per cluster) like k-means; it was p x K.
* `"dbscan"` fits now fill `extras$core_points` with the indices of core points (at least `minPts` points, itself included, within `eps`); it was always empty.
* `"hclust"` and `"agnes"` fits on a `dist` input now record the true metric in `distance_info$metric` (the `"Metric"` attribute of a `daisy`/`mixeddistance()` object, the `"method"` attribute of a `stats::dist()` object, else `"precomputed"`); it was always `"euclidean"`. `"pam"` and `"dbscan"` use the same rule.
* `prototypes()` no longer returns `NULL` for centroid fits and `metacluster()` fits. For k-means, GMM and hierarchical fits it returns the observed row nearest to each center; for a `metacluster_fit` it returns the consensus medoid of each cluster (smallest mean consensus dissimilarity to the other members). Row indices are in the `"row_ids"` attribute.
* `validate()` gains an explicit `seed` argument: on raw data every fit in the `k` grid and its bootstrap refits use it, so `validate(X, method, k, seed = 1)` is reproducible. Previously the seed could only be passed through `...`.
* `validate()`'s `per_cluster_table` now has columns `cluster`, `size` and `mean_silhouette`; the silhouette column was named `x`.
* `metacluster()` chooses the number of consensus clusters by a new rule: the `k` whose consensus cut has the highest mean adjusted Rand index with the candidate partitions, among cuts whose smallest cluster has at least `min_size` observations (default `max(2, ceiling(0.01 * n))`), ties to the smaller `k`. The previous rule (mean silhouette on `1 - C`) grows with `k` because the consensus is built from the large-`k` candidates too, so it tended to pick the upper end of the grid, sometimes with a one-observation cluster. New arguments `select = c("ari", "silhouette")` and `min_size`; `select = "silhouette"` restores the old criterion (with the size guard). `selection_summary` gains `mean_ari`, `min_size` and `eligible`. The selected `k` and the final clusters can change.
* `validate()` bootstrap ARI now compares the reference and bootstrap partitions on the distinct resampled rows only; duplicated draws made it optimistic (Monti et al., 2003). Values are lower than before. The standard deviation over resamples is added to the metrics table as `bootstrap_ari_sd`.
* `plotsilhouette()` now groups observations by cluster and sorts widths decreasingly within each cluster. `plotcoassoc()` orders rows and columns by consensus cluster (dendrogram order within cluster), marks cluster boundaries, and has axis labels, a subtitle and a fixed 0 to 1 colour scale.
* `ceterisparibus()` gains `grid_type = c("uniform", "quantile")`. The default numeric grid is now equally spaced over the observed range (`"uniform"`), so the tails are profiled as densely as the centre; the previous quantile grid, sparse in the tails, is available as `grid_type = "quantile"`. Default profiles change.
* `membership()` returns the hard 0/1 indicator matrix for methods without soft assignments (k-means, PAM, hierarchical, DBSCAN, k-prototypes, KMM) and for `metacluster_fit` objects, instead of `NULL`; GMM still returns posterior probabilities.
* `plotfeatureprofiles()` now accepts a `cluster_fit` or `metacluster_fit` directly (it calls `explore()` first), not only `explore()` output.

# phynotype 0.6.4

* `cluster()` now accepts a `dist` object for `method = "pam"` (via `cluster::pam(diss = TRUE)`) and `method = "dbscan"`, giving a Gower plus PAM path for mixed data with `mixeddistance()`. Fits on a `dist` object cannot predict new data and say so.
* Documented the name clash between `phynotype::cluster()` and `survival::cluster()` in `?cluster`, the README and the vignette; use `phynotype::cluster()` when both packages are attached.

# phynotype 0.6.3

Exported functions are renamed to glued lowercase (no underscores). The old names remain as deprecated wrappers for one release (see `?"phynotype-deprecated"`). S3 generics are renamed together with their methods (for example `plot_biplot()` and `plot_biplot.cluster_fit()` become `plotbiplot()` and `plotbiplot.cluster_fit()`). Class names (`cluster_fit`, `metacluster_fit`, `feature_importance`, `ceteris_paribus`, ...) and result fields such as `$n_clusters` are unchanged.

| Old | New |
|---|---|
| `adjusted_rand_index()` | `adjustedrandindex()` |
| `ceteris_paribus()` | `ceterisparibus()` |
| `feature_importance()` | `featureimportance()` |
| `lime_explain()` | `limeexplain()` |
| `method_used()` | `methodused()` |
| `mixed_distance()` | `mixeddistance()` |
| `n_clusters()` | `nclusters()` |
| `plot_biplot()` | `plotbiplot()` |
| `plot_cluster_sizes()` | `plotclustersizes()` |
| `plot_clusters()` | `plotclusters()` |
| `plot_coassoc()` | `plotcoassoc()` |
| `plot_consensus()` | `plotconsensus()` |
| `plot_dendrogram()` | `plotdendrogram()` |
| `plot_feature_profiles()` | `plotfeatureprofiles()` |
| `plot_silhouette()` | `plotsilhouette()` |
| `prepare_mixed_data()` | `preparemixeddata()` |
| `scale_color_phynotype()` | `scalecolorphynotype()` |
| `scale_fill_phynotype()` | `scalefillphynotype()` |
| `theme_phynotype()` | `themephynotype()` |

