# Source code 

https://github.com/icpm-kth/uqsa

# Release

2023a

# License

The code is distributed under the GNU General Public License v3.0.

# Installation

```R
# requires the 'remotes' package
remotes::install_github("icpm-kth/uqsa")
```

Alternatively, download a release `tar.gz` or `zip` file and run

```sh
R CMD INSTALL uqsa*.{tar.gz,zip}
```

## Prerequisites

The R package `uqsa` depends on the following packages, which might need to be installed beforehand:
* parallel, VineCopula, MASS, ks, R.utils, deSolve, reshape2, ggplot2;
* the R package `icpm-kth/SBtabVFGEN`, used to generate vector field files from SBtab files (it can be installed by running `remotes::install_github("icpm-kth/SBtabVFGEN")`);
* the R package `icpm-kth/rgsl`, used to solve ODEs in C using functions from the GNU scientific library (gsl) (you can install it by running `remotes::install_github("icpm-kth/rgsl")`).

Besides, an R kernel for jupyter notebooks [IRkernel](https://github.com/IRkernel/IRkernel) is required to run the Jupyter notebook with examples.

All user visible functions have a manual (e.g. run `> ?ABCMCMC` in R)

***

# Demos

A simple example using the AKAR4 model is available as a Jupyter notebook in the file [`UQ_AKAR4.ipynb`](https://github.com/icpm-kth/uqsa/blob/master/UQ_AKAR4.ipynb). You can run it locally after installing Jupyter (read [here](https://jupyter.org/install) for further imformation).

Three larger examples are available in the form of R scripts and can be run locally or (preferably) on a computer cluster:
* [AKAP79 ODE model](https://github.com/icpm-kth/uqsa/blob/master/inst/extdata/AKAP79/runABCMCMC_AKAP79.R)
* [CaMKII ODE model](https://github.com/icpm-kth/uqsa/blob/master/inst/extdata/CaMKII/runABCMCMC_CaMKII.R)
* [AKAR4 stochastic model](https://github.com/icpm-kth/uqsa/blob/master/inst/extdata/AKAR4/runABCMCMC_AKAR4_withStochasticStimulation.R)

For the ODE models we added measurement noise or used a acceptance probability in order to allow the use of ABC ([Alahmadi et al 2020](http://dx.doi.org/10.1098/rsos.191315)).
  
The demo R scrips can be found in the folder [`inst/extdata`](https://github.com/icpm-kth/uqsa/tree/master/inst/extdata).