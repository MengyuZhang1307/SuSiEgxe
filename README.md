# SuSiEgxe (SuSiE in gene-environment studies)

## Description

SuSiEgxe is an R package for fine-mapping of 2df joint test in GEI meta-analysis with binary exposure.

## Installing

SuSiEgxe imports R packages 
[Matrix](https://cran.r-project.org/web/packages/Matrix/index.html),
[crayon](https://cran.r-project.org/web/packages/crayon/index.html),
[mvtnorm](https://cran.r-project.org/web/packages/mvtnorm/index.html).

To install SuSiEgxe from GitHub, please use

```
devtools::install_github("MengyuZhang1307/SuSiEgxe", ref = "main")
```
## Example data

A simulated locus (`inst/example/int_k3_example.rds`) and a script that runs it (`inst/example/int_k3_example.R`) are included. See the vignette (`vignette("SuSiEgxe")`) for a walk-through.

## Version

The current version is 0.2.0 (Oct 3, 2026). See the vignette (`vignette("SuSiEgxe")`) for the change log.

## License

This software is licensed under GPL-3. Parts of the code are adapted from [susieR](https://github.com/stephenslab/susieR) (BSD 3-clause license); see `inst/COPYRIGHTS`.

## Preprints
doi: https://doi.org/10.1101/2025.10.06.25337440

## Contact

Please refer to the R help document of SuSiEgxe for specific questions about each function. 
For comments, suggestions, bug reports and questions, please contact Mengyu Zhang (mengyu.zhang@uth.tmc.edu). 
For bug reports, please include an example to reproduce the problem without having to access your confidential data.

