# Prerequisites
The R package `uqsa` depends on the following packages, which need to be installed beforehand:
* parallel, VineCopula, MASS, ks, R.utils, deSolve, reshape2, ggplot2;
* the R package `icpm-kth/SBtabVFGEN`, used to generate vector field files from SBtab files (it can be installed by running `remotes::install_github("icpm-kth/SBtabVFGEN")`);
* the R package `icpm-kth/rgsl`, used to solve ODEs in C using functions from the GNU scientific library (gsl) (you can install it by running `remotes::install_github("icpm-kth/rgsl")`).

Besides, an R kernel for jupyter notebooks [IRkernel](https://github.com/IRkernel/IRkernel) is required to run the Jupyter notebook with examples.

All user visible functions have a manual (e.g. run `> ?ABCMCMC` in R)

***

# Import model and data from an SBtab file into R

The R package `uqsa` imports systems biology models and corresponding data stored in SBtab files. SBtab is a table format for system biology. An SBtab Document is a set of tables that represent reactions, compounds, parameters, and measured data that correspond to simulations of the model under certain input conditions and initial values. Models can be automatically interconverted between the SBtab format and other modelling formats, such as SBML. For more information about SBtab please refer to [the official git repository](https://github.com/tlubitz/SBtab).

An SBtab document is a collection of [tsv](https://en.wikipedia.org/wiki/Tab-separated_values) files, each containing different information about model and data. All the .tsv files must be located in the same directory. In the following, `SBtabDir` denotes a character variable containing the path of the directory with the SBtab files. 

Functions `import_from_SBtab` and `import_experiments` (defined in file "import_from_SBtab.R") allow to import, respectively, a model and its corresponding experimental data from SBtab files.

## `import_from_SBtab` - Import Systems Biology Models given in Tabular Form

```
import_from_SBtab <- function(SBtabDir)
```
This function uses SBtabVFGEN to read a series of tsv files, each containing one systems biology table that together create a model (Reactions, Parameters, etc.). The model is converted to a vfgen compatible file. This file is processed by vfgen through a system call to create source code for R (deSolve) and C (GSL solvers).

This requires [vfgen](https://github.com/WarrenWeckesser/vfgen) to be installed (it is not an R package).

**Input arguments**

* `SBtabDir` (string) - local directory that contains the`.tsv` files with SBtab content

**Output**(list)

The model as a list of data.frames, one per tsv file, the Document title is attached as a comment attribute: `comment(model)` outputs "Document Title". The list contains the following elements:
    - `Compound`
    - `Compound`
    - `Compound`
    - `Compound`
    - `Compound`
    - `Compound`
    - `Compound`


_Example_

```
model <- import_from_SBtab(SBtabDir)
comment(model)
source("model.R")
```

By running function `import_from_SBtab`, two files are created in folder `SBtabDir`:
* `model_name.vf` - SBtab file converted into vfgen 
* `model_name.R` - file containing the _vector field_ and the _jacobian_ of the ODE model described in the SBtab file


## `import_experiments` - Reads the Data and Model Contained in an SBtab Document (tsv)
```
import_experiments <- function(modelName=NULL, SBtabDir)
```
This function imports the information contained in the SBtab document using the SBtabVFGEN package.
The data contents are reorganised into a list of simulation experiments (initial values, measurement time points, etc.).

**Input arguments**
* `modelName` (character) - name of the SBtab document
* `SBtabDir` (character) - local directory that contains the`.tsv` files with SBtab content

**Output** (list)
List `experiments` of simulation experiments and data corresponding to that simulation. Each element `experiments[[i]]` of the list corresponds to a simulation experiment and it is, in turn, a list with the following elements:
    - `initialState` (numeric) - vector of initial states of the experiment
    - `input` (numeric) - vector of inputs to the experiment
    - `outputTimes` (numeric) - vector of time points at which the output measurements of the experiments were performed
    - `outputNames` (character) - vector of names of the corresponding output compounds
    - `outputId` (character) - strings with the SBtab id of the corresponding output compounds
    - `outputValues` (numeric) - vector of the same length as `outputTimes`, containing the time measurements of the output
    - `outputFunction` (function) - function that transforms the state vector (given as input) into a vector of outputs, corresponding to the quantity measured in the considered experiment
    - `errorNames` (character) - (if available in the SBtab) vector of names of the error measurements
    - `errorValues` (numeric) - (if available in the SBtab) vector of of the same length as `outputTimes`, containing the measurement errors at each time point

***

# Simulate Systems Biology Models

A fundamental task performed in our toolset is simulating from the model (imported from an SBtab document), given different choices of initial states, parameters and inputs. The functions defines in file "runModel.R" are related to this task.

## ``runModel`` - Simulate an Experiment using an ODE Model
```
runModel <- function(experiments, modelName,  parABC, parMap=identity, mc.cores = detectCores())
```

Simulation experiments (imported with `import_experiments`) consist at least of initial values for the state variables, a parameter vector, and a list of times at which the solution needs to be known.

This function uses the GSL solvers, or the R solver deSolve [default] to simulate the ODE model with the initial states and input characteristic of the experiments provided in input. In addition, a model usually has observables: values that depend on the state variables and can be measured in a real experiment. These are modeled by output functions.

 We distinguish normal parameters and input parameters. Input parameters are known and not subject to any estimation
#' procedure. Furthermore, they are meant to represent the
#' experimental conditions, so they are either under direct control of
#' the experimenter or very carefully measured. The inputs are
#' probably different for each simulation experiment in at least one
#' value.
#'
#' If the environment variable is set to "C", then this function will
#' attempt to compile the file modelName_gvf.c to a shared library
#' modelName.so, if it doesn't already exist.
#'
#' @export
#' @param experiments list of experiments to simulate
#' @param modelName used to find model files and functions within the
#'     file (a prefix)
#' @param parABC a matrix of column vectors; each column
#'     contains a vector of both normal parameters (e.g. kinetic
#'     params like kf and kr) and input_parameters (concatenated in
#'     that order). With N columns, N simulations will be performed.
#' @param mc.cores number of cores to use (defaults to 8)
#' @return output function values


Function `runModel` simulates an ODE system given `n_sim` different sets of initial condition, parameters and inputs, time vectors and outputs. The `n_sim` simulations are performed in parallel.

**Input** to `runModel`:
*	`y0` - a vector of initial conditions, whose dimension is equal to the dimension of the state variables
*   `modelFunctionName` - a string with the name of the model
*   `params_inputs` - a matrix of dimension `(n_params + n_input) * n_sim`, whose columns (each one related to one simulation) are vectors where the first part corresponds to the parameter vector, and the second part to the input vector
*   `outputTimes_list` - list of vectors of times at which the ODE solution has to be computed (each vector corresponding to one simulation)
*   `outputFunctions_list` - list of functions that transform a state vector (given in input) into a vector of outputs
*   `environment = R` - to integrate the ODE system with the R-solver lsode (from the R package `deSolve`), or `environment = C` to use the C-solver  gsl_odeiv2 (from the C library `gsl`). The default value is set at `environment = R`.
*	`mc.cores` - number of cores to use in the parallelization. The default value is set at mc.cores = 8.

The **output** of `runModel` is a list of length `n_sim`. Each element of the list is:
*   a vector with the output of the approximated solution of the ODE system in correspondence of the the time points defined in the `outputTimes_list`, if the output of the simulation is one dimensional
*   a matrix, whose columns are the output of the approximated solution of the ODE system in correspondence of the the time points defined in the `outputTimes_list`, if the output is multidimensional.


### Copula functions
```
makeIndepCopula <- function(ll, ul)
```
Function `makeIndepCopula` generates a copula for independent variables that are uniformly distributed.

**Input** to `makeIndepCopula`:
* `ll` - vector of lower limits: ll[i] is the lower limit of random variable x[i]
* `ul` - vector of upper limits: ul[i] is the upper limit of random variable x[i]

The **output** of `makeIndepCopula ` is a list of elements:
* `copula` - R-vine copula representing the prior distribution
* `U` - marginal probability samples
* `Z` - cumulative density values for U
* `Y` - probability density values of U


```
fitCopula <- function(X,ll,ul, nCores) 
```
**Input** to `fitCopula`:
* `X` - matrix whose rows are sample that characterizes the traget distribution
* `ll` - vector of lower limits: ll[i] is the lower limit of variable x[i]
* `ul` - vector of upper limits: ul[i] is the upper limit of variable x[i]
* `nCores` - number of cores available for the parallelization of the simulation

The **output** of `fitCopula ` is a list of elements:
* `copula` - R-vine copula representing the prior distribution
* `U` - marginal probability samples
* `Z` - cumulative density values for U
* `Y` - probability density values of U

### Pre-calibration sampling

```
preCalibration <- function(experiments, modelName, parDefVal, parIdx, npc, copula, U, Z, nCores, environment)
```
Function `preCalibration` runs the pre-calibration sampling basing on data from the experiments given in input

**Input** to `preCalibration`:
*   `experiments` - a list of experiments, with the data to be used for the pre calibration
*   `modelName` - name of the model
*   `parDefVal` - vector with default parameters 
*   `parIdx` - vector of indices corresponding to the elements of the parameter vector on which the uncertainty quantification has to be performed
*   `npc` - number of pre-calibration samples to be produced
*   `copula` - R-vine copula representing the prior distribution
*   `U` - marginal probability samples
*   `Z` - cumulative density values for U
*   `getScore` - function that computes the distance between simulated and experimental data. 
*   `nCores` - number of cores available for the parallelization of the simulation
*   `environment = R` - to integrate the ODE systems with the R-solver lsode (from the R package `deSolve`), or `environment = C` to use the C-solver  gsl_odeiv2 (from the C library `gsl`). The default value is set at `environment = R`.

The **output** of `preCalibration` is a list of elements:
*   `preDelta` - vector of scores (distances) related to each of the `npc` sampled parameters. Each score is computed as the average of the scores (distances) between the data simulated with one of the sampled parameter, and all the experimental data from the experiments given in input.
*   `prePar` - matrix of `npc` rows corresponding to one sample of the parameter vector (the part on which the uncertainty quantification is performed, therefore the number of columns of `prePar` is equal to the length of `parIdx`)

### Get starting parameters
```
getMCMCPar <- function(prePar, preDelta, p, sfactor, delta, nChains)
```

Function `getMCMCPar` determines the starting parameters and covariance matrix to start the ABCMCMC algortihm with.

**Input** to `getMCMCPar`:
*   `prePar` - matrix whose rows correspond to parameters obtained from pre-calibration, as the matrix `prePar` that function `preCalibration` outputs
*   `preDelta` - vector of scores (distances) related to each of the parameters in `prePar`, as the vector `preDelta` that function `preCalibration` outputs
*   `p` - fraction of samples with shortest distance from the experimental data to choose from the pre-calibration samples
*   `sfactor` - scaling factor
*   `delta` - similarity cutoff, used to determine whether the simulated data are "close" to the experimental data
*   `nChains` - number of starting parameter to pick randomly from the parameters in `prePar`, corresponding to the number of MCMC chains that will be run with the ABCMCMC method 

The **output** of `getMCMCPar` is a list of elements:
*   `Sigma` - multivariate normal covariance of Markov chain transition kernel
*   `startPar` - matrix of `nChains` rows, where each of the rows corresponds to a starting parameter (the part on which the uncertainty quantification is being performed) for an ABCMCMC chain. The number of columns is therefore equal to the number of elements of the parameter vectors on which the uncertainty quantification is performed.

### Get ABCMCMC draws
```
ABCMCMC <- function(experiments, modelName, startPar, parIdx, parDefVal, nSims, Sigma0, delta, U, Z, Y, copula, ll, ul, nCores, environment)
```
*    `experiments` - a list of experiments, with the data to be used to compare the simulated data to
*    `modelName` - name of the SBtab model
*    `startPar` - vector representing the starting parameter vector (part involved in the uncertainty quantification) of the chain 
*    `parIdx` - vector of indices corresponding to the elements of the parameter vector on which the uncertainty quantification has to be performed
*    `parDefVal` - vector with default parameters 
*    `nSims` - number of samples required from each ABC-MCMC chain 
*    `Sigma0` - covariance matrix to use in the transition kernel. The number of rows and the number of columns are equal to the length of the number of elements of the parameter vector on which the uncertainty quantification is performed
*    `delta` - similarity cutoff, used to determine whether the simulated data are "close" to the experimental data
*    `U` - marginal probability samples
*    `Z` - cummulative density values for U
*    `Y` - probability density values of U
*    `copula` - R-vine copula representing the prior distribution
*    `ll` - lower limit of parameter values
*    `ul` - upper limit of parameter values
*    `getScore` - function that computes the distance between simulated and experimental data. 
*    `nCores` - number of cores available for the parallelization of the simulation
*    `environment = R` - to integrate the ODE systems with the R-solver lsode (from the R package `deSolve`), or `environment = C` to use the C-solver  gsl_odeiv2 (from the C library `gsl`). The default value is set at `environment = R`.

The **output** of `ABCMCMC` is a matrix of `nSim` rows, where each row corresponds to a parameter (the part involved in the uncertainty quantification) of the ABCMCMC chain.


### Check fit of newly sampled parameters with previous experimental data

Values of parameters sampled using a given dataset can be checked against old data by means of the following function:
```
checkFitWithPreviousExperiments <- function(currentExpSet, experimentsIndices, modelName, draws, experiments, parVal, parIdx, getScore, delta, environment, nCores, nChains)
```

**Input** to `checkFitWithPreviousExperiments`:
*    `currentExpSet` - index of the experimental dataset used to obtain `draws` 
*    `experimentsIndices` - list of indices of the experiments, sorted according to the order in which we want to use them. The parameter samples in `draws` will be checked against the experimental data from the first dataset to the dataset immediately before `currentExpSet`.
*    `modelName` - name of the SBtab model
*    `draws` - matrix with parameter draws (each row corresponds to a sample), as the output of `ABCMCMC` function
*    `experiments` - a list of experiments, with the data to be used to compare the simulated data to
*    `parVal` - vector with default parameters 
*    `parIdx` - vector of indices corresponding to the elements of the parameter vector on which the uncertainty quantification has to be performed
*    `getScore` - function that computes the distance between simulated and experimental data. 
*    `delta` - similarity cutoff, used to determine whether the simulated data are "close" to the experimental data
*    `environment = R` - to integrate the ODE systems with the R-solver lsode (from the R package `deSolve`), or `environment = C` to use the C-solver  gsl_odeiv2 (from the C library `gsl`). The default value is set at `environment = R`.
* `nCores` - number of cores available for the parallelization of the simulation
* `nChains` - number of parallel Markov Chains as previously used in `ABCMCMC`

**Output** of `checkFitWithPreviousExperiments`:
* `draws` - a matrix whose rows are a subset of the rows from the input matrix `draws`, that represent parameters that fit also the previous experimental dataset


