# Comparison with original leafcutter

## Implementation differences

The clustering is identical, but the model fitting and implementation between the R version of leafcutter and the python version has a few differences.

Firstly the R version is based on Stan, while the python version used pyro/pytorch under the hood, both still use Dirichlet-Multinomial modeling for junction counts across clusters and conditions.

## Algorithmic differences

| Approach | R | Python |
|----------|---|--------|
| Model fitting | Full model initialized from null model fit | Full model selected from one initialized from full model or Bayesian Ridge Regression fit |
| Timeout | 30 second timeout | None |
| Concentration parameter | Shared concentration across all K junctions in cluster | Per-junction concentration |

# An applied example

We ran the same data through both python and R pipelines with the same input data.

### The example data

In this case we're using [Geuvadis data](https://www.nature.com/articles/nature12531) which are lymphoblastoid cell lines derived from donors recruited from different populations. Within these data, we are studying splicing differences that vary across male vs. female donors accounting for the population as a confounder; for this comparison, we are only considering samples produced by the same lab.

Below are a breakdown of the sample numbers and metadata.

![Histogram of sex and population sample counts.](images/Geuvadis_metadata_breakdown.png)

### Comparison of p-values produced between the two implementations

Below are scatter plots standard (left) and zoomed in (right) of the FDR adjusted p-values from both implementations.

![A scatter plot of the -log10(FDR adjusted p-values) from both implementations](images/leafcutter_pvalue_scatterplot_v2.png){ width="450" }
![Zoomed in scatter plots of the -log10(FDR adjusted p-values) from both implementations](images/leafcutter_pvalue_scatterplot_zoom_v2.png){ width="450" }

Dotted lines indicate the x = y line and the solid lines indicate p-adjusted = 0.05.

You'll notice that these are highly correlated (Pearson R = 0.968), but not identical.

| Significant R | Significant Python | Count |
|---------------|--------------------|-------|
| Y | Y | 52 |
| N | N | 27,692 |
| Y | N | 9 |
| N | Y | 34 |

It shouldn't be shocking, given the different implementations that these aren't identical; it also looks like the python version is finding slightly more exclusively significant clusters than the R version. Many of these are close to p-adjusted in 0.05.

![Histogram of the exclusively significant p-adjusted values from both implementations.](images/leafcutter_nonoverlapping_pvalue_histogram_v2.png){ width="600" }

Finally, there are a 6 python-only clusters that were successfully fit which were timeouts or failed initializations for the R version.

## Performance

Lastly looking at performance, the python version is modestly more CPU efficient and comparable in runtime, however requires slightly more memory (for this comparison R comes in at 972 MB and the python version comes in at 1.07 GB on a single thread on an ARM v6 CPU). The memory required will vary depending on the sample size, number of variables in the model, and the number of threads. 

![Bar plot of CPU efficiency (left), and runtime (right) across threads for both implementations.](images/Performance_comparison_v2.png){ width="900" }

One other noteworthy thing is that the runtime does vary by ARM architecture versions. We had versions 3-6 available to test on and found that version 6 had a much better runtime on this dataset (using 4 threads). 

![Bar plot of runtime across different ARM versions.](images/ARM_version_performance_comparison.png){ width="400" }

## References

- Original leafcutter: [Li et al. 2018, Nature Genetics](https://www.nature.com/articles/s41588-017-0004-9)
- leafcutter2: [Fair et al. 2024, Nature Genetics](https://doi.org/10.1038/s41588-024-01872-x)
- Geuvadis data: [Lappalainen et al. 2013, Nature](https://www.nature.com/articles/nature12531)
