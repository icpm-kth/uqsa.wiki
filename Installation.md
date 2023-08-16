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

The R package `uqsa` contains examples that in addition to the normal package dependencies also use
* reshape2, ggplot2;
* the R package `icpm-kth/SBtabVFGEN`, used to generate vector field files from SBtab files (it can be installed by running `remotes::install_github("icpm-kth/SBtabVFGEN")`); 
    - `SBtabVFGEN` benefits from having `libSBML` installed with R bindings; this is not a hard dependency, but required for export to SBML, L2V4.
    - `hdf5r` is also of (very minor) optional benefit.
* the R package `icpm-kth/rgsl`, used to solve ODEs in C using functions from the GNU scientific library (gsl) (you can install it by running `remotes::install_github("icpm-kth/rgsl")`).
    - you also need to install the [GNU Scientific Library](https://www.gnu.org/software/gsl/) itself (the rgsl package was tested on MACOS and some GNU Linux platforms [debian, ubuntu])
* The auto-generation of code, be it GSL odeiv2 compatible code or R code for each model is done using the shell script in `icpm-kth/RPN-derivative`; that package has several backends for analystic (symbolc) math (the thing that computer algebra systems do)
    - [maxima](https://maxima.sourceforge.io/)
    - [yacas](http://www.yacas.org/index.html)
    - the [RPN-derivative](icpm-kth/RPN-derivative) package itself has a code to perform derivatives (needs `make && sudo make install`)

An R kernel for jupyter notebooks [IRkernel](https://github.com/IRkernel/IRkernel) is required to run the Jupyter notebook with examples.

### Note on Model code

Strictly speaking auto-generation of code is not required, the user can also hand-craft the model code and just not use any of the SBtab related functionality. This package only requires either R code for `deSolve` or C code for `gsl_odeiv2` (https://www.gnu.org/software/gsl/doc/html/ode-initval.html)

All user visible functions have a manual (e.g. run `> ?ABCMCMC` in R)


***

# Example Models

A simple example using the AKAR4 model is available as a Jupyter notebook in the file [`UQ_AKAR4.ipynb`](https://github.com/icpm-kth/uqsa/blob/master/UQ_AKAR4.ipynb). You can run it locally after installing Jupyter (read [here](https://jupyter.org/install) for further imformation).

Three larger examples are available in the form of R scripts and can be run locally or (preferably) on a computer cluster:
* [AKAP79 ODE model](https://github.com/icpm-kth/uqsa/blob/master/inst/extdata/AKAP79/runABCMCMC_AKAP79.R)
* [CaMKII ODE model](https://github.com/icpm-kth/uqsa/blob/master/inst/extdata/CaMKII/runABCMCMC_CaMKII.R)
* [AKAR4 stochastic model](https://github.com/icpm-kth/uqsa/blob/master/inst/extdata/AKAR4/runABCMCMC_AKAR4_withStochasticStimulation.R)

For the ODE models we added measurement noise or used a acceptance probability in order to allow the use of ABC ([Alahmadi et al 2020](http://dx.doi.org/10.1098/rsos.191315)).
  
The demo R scrips can be found in the folder [`inst/extdata`](https://github.com/icpm-kth/uqsa/tree/master/inst/extdata).