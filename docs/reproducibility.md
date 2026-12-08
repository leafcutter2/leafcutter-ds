# Important notes on reproducibility

## ARM version differences and pyro

One thing we noticed when looking at fits produced from version 1.0.0 of leafcutter-ds is that there was some minor stability issues across re-runs of the same data. Below are the leafcutter-ds results from run across different ARM architecture versions [the same Geuvadis comparison we previously ran](comparison.md).

![Scatterplots of -log10(p) value on leafcutter version 1.0.0](images/ARM_version_reproducibility_correlation_old_zoom.png)

We observed, especially at higher p-values, there was variability amongst outputs for different ARM architecture versions.

There are a couple of reasons for this:

- Version 1.0.0 used float32 based computations, which are less robust to small changes.  
- The backend of this version of leafcutter-ds is based on [pyro](https://pyro.ai/), which uses [pytorch](https://pytorch.org/) backend that [does not guarante reproducibility across platforms](https://docs.pytorch.org/docs/2.15/notes/randomness.html).  

## Changes to improve reproducibility
That's why as of version 2.1.0 we've switched to float64 based computation as the default. Float64 computation shows much better reproducibility between ARM architecture versions below:

![Scatterplots of -log10(p) value on leafcutter version 2.1.0](images/ARM_version_reproducibility_correlation_zoom.png)

Among replicate runs (same leafcutter-ds version, python version, and same ARM architecture version) we produced byte identical outputs. However if you want complete reproducibility, it is important to note which ARM version and python verison you ran your analysis on.


