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

The model as a list of data.frames, one per tsv file, the Document title is attached as a comment attribute: `comment(model)` outputs "Document Title". The list contains the following elements, containing information about several parts of the model:
    - `Compound` (list)
    - `Input` (list)
    - `Output` (list)
    - `Parameter` (list)
    - `Reactions` (list)
    - `Expressions` (list) - expressions that relate compounds and parameters with each other
    - `Experiments` (list) - list with information about experiments. Detailed information about each experiments is saved in different variables, one variable for each experiment.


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

A fundamental task performed in our toolset is simulating from the model (imported from an SBtab document), given different choices of initial states, parameters and inputs. The functions defined in file "runModel.R" are related to this task.

Simulation experiments (imported with `import_experiments`) consist at least of initial values for the state variables, a parameter vector, and a list of times at which the solution needs to be known. In addition, a model usually has observables: values that depend on the state variables and can be measured in a real experiment. These are modeled by output functions, also imported via `import_experiments`.

We distinguish normal parameters (that we refer to as _parameters_) and input parameters (that we call _inputs_). _Input_ parameters are known and not subject to any estimation procedure. Furthermore, they are meant to represent the experimental conditions, so they are either under direct control of the experimenter or very carefully measured. The inputs are probably different for each simulation experiment in at least one value.

## ``runModel`` - Simulate an Experiment using an ODE Model
```
runModel <- function(experiments, modelName,  parABC, parMap=identity, mc.cores = detectCores())
```

This function uses the GSL solvers, or the R solver deSolve [default] to simulate the ODE model with the initial states and input characteristic of the experiments provided in input.

If the environment variable is set to "C", then this function will attempt to compile the file modelName_gvf.c to a shared library modelName.so, if it doesn't already exist.

**Input arguments**
* `experiments` (list) - experiments to simulate. Each experiment variable is an element of the variable `experiments` that is imported via function `import_experiments`
* `modelName`(character) - used to find model files and functions within the file (a prefix)
* `parABC` (numeric) - a matrix of column vectors; each column contains a vector of both normal parameters (e.g. kinetic parameters like kf and kr) and input_parameters (concatenated in that order, i.e. first parameters, then inputs). If the number of columns is N, N simulations will be performed.
* `mc.cores` (integer) - number of cores to use (defaults to 8)
* `parMap` (function) - re-mapping function to apply to parameters (e.g. to switch from a linear to a logarithmic scale)

**Output** (list)

List `out` whose elements correspond to a simulation for each experiment provided in the input argument `experiments`. Each element is in turn a list, with elements:
     - `state` (numeric) - value of the approximated solution of the ODE system at each time point as the experimental measurements
     - `func` (numeric) - value of the output at each time point as the experimental measurements

## ``checkModel`` - Find the simulation file for a given model
```
checkModel <- function(modelName,modelFile=NULL)
```

This function returns the model name, with some additional comments about the file. 
As an alternative to this function, it is sufficient to write 
```
modelName <- "test_ode_model"             # or some other model name
comment(modelName) <- "test_ode_model.so" # or .R
```

This function will not attempt to find a model file, other than in the current directory. But, checkModel will compile a GSL compatible C source file into a shared object if modelFile ends with `.c` and stop if that doesn't work. 
In any case, this function stops execution if the model file doesn't exist.

**Input arguments**
* `modelName` (character)
* `modelFile` (character) - a string, if the model file is different from "modelName.R". If the file name ends in `.c`, the c source will be compiled to a shared library.

**Output** (character)
The returned value is "modelName" with an additional comment about which file to use for simulations.


## `makeObjective` - Creates Objective functions from ingredients

```
makeObjective <- function(experiments,modelName,distance,parMap=identity,mc.cores=detectCores())
```

This function creates a function `obj` (closure), that is used in the ABCMCMC parameter estimation. The created function `obj` (the output of `makeObjective`) accepts only one argument in input: a vectorial parameter or a matrix of parameters, with each column corresponding to a vectorial parameter. In the former case (if the input to `obj` is one vectorial parameter), function `obj` simulates the model `modelName` with the parameter provided in input (after having applied the `parMap` transformation), and outputs the distance (specified in function `distance`) between the simulated data and the experimental data (found in the list `experiments`). If the argument given in input to `obj` is a matrix, the same procedure is repeated for all columns of this matrix, since each column corresponds to a vectorial parameter, and the output is a vector of length equal to the number of columns of the input matrix, where each value corresponds to the distance between experimental data and data simnulated with the corresponding vectorial parameter.

**Input arguements**
* `experiments` (list) - simulation experiments
* `modelName` (character) - model name as a string, and model storage file as comment to this variable
* `distance` (function) - function that calculates ABC scores, i.e. distance between experimental and simulated data
* `parMap` (function) - a function that transforms ABC variables into acceptable model parameters (e.g. allowing to switch from linear to logarithmic scale)
* `mc.cores` (integer) - number of cores available for the parallelization

**Output** (function)
The output is a function that accepts one argument as input (a numeric vector or a matrix, corresponding to one or multiple vectorial parameters, respectively) and outputs the distance between experimental data and data simulated from the model with the parameters provided in input.

***

# Perform Approximate Bayesian Computation Sampling of Model Parameters (via ABC-MCMC)

The Approximate Bayesian Computation Markov chain Monte Carlo (ABCMCMC) algorithm is implemented in our toolset in function `ABCMCMC`. In the ABCMCMC algorithm, parameters are proposed and used to simulate the model. The simulated data are then compared with the experimental data. Usually, not all the experimental data are used in this process. It is therefore interesting to check if a chain of sampled parameters is "in agreement" with another set of experimental data, which was not use to generate the ABCMCMC chain of samples. This can be performed with function `checkFitWithPreviousExperiments`.

## `ABCMCMC` - Build a chain of parameters approximately distributed as the posterior distribution of model parameters
```
ABCMCMC <- function(objectiveFunction, startPar, nSims, Sigma0, delta, dprior, acceptanceProbability=NULL)
```

The `ABCMCMC` function generates chains of sample parameters using the ABCMCMC algorithm. These samples are approximately distributed as the posterior probability of the model parameters. To build a chain, the algorithm considers the (current) last value in the chain and proposes a parameter that is sampled from a multivariate normal distribution that is cenetred in the current parameter and has an adaptive modification of `Sigma0` as covariance matrix. The covariance matrix `Sigma0` is adaptively modified: if the chain gets stuck, a regularization is performed. After 4 regularizations, the chain is aborted. Then, to understand if the proposed parameter just sampled is "in agreement" with the experimental data, function `objectiveFunction` is called with the proposed parameter as input: `objectiveFunction` simulates the model and computes the distance between the experimental data and the data simulated with the proposed parameter. If this distance is larger that the threshold `delta`, then the proposed parameter "is not likely" to have generated the experimental data, therefore the proposed parameter is rejected and the next value of the ABCMCMC chain is set as equal to the current parameter. Instead, if the the distance between experimental and simulated data is less or equal than the threshold `delta`, the proposed parameter is accepted with probability equal to the minimum between 1 and the ratio of prior probability density (function `dprior`) evaluated in the proposed and current parameter, respectively.

**Input arguments**
* `objectiveFunction` (function) - function that, given a (vectorial) parameter as input, simulated the model and outputs the distance between experimental data and data simulated from the model with the parameter provided in input
* `startPar` (numeric) - parameter (as vector) that corresponds to the starting parameter of the chain
* `nSims` (integer) - requested number of samples in the output chain
* `Sigma0` (numeric) - matrix with both dimensions equal to the length of the (vectorial) model parameter, corresponding to the covariance matrix of the desired proposed moves in the parameter space. In the ABCMCMC algorithm this covariance matrix is slightly modified and regularized to enhance the exploration of the parameter space and the convergence of the method
* `delta` (numeric) - ABC acceptance threshold
* `dprior` (function) - function that evaluates the prior probability density function of the parameter given in input

**Output** (list)
The output of `ABCMCMC` is a list containing the following data:
* `draws` (numeric) - a matrix with `nSims` rows and a number of columns equal to the length of the model parameter. Each row corresponds to a sample in the ABCMCMC chain
* `scores` (numeric) - vector of length `nSims` containing distances between experimental data and data simulated with the corresponding ABCMCMC samples (stored in `draws`)
* `acceptanceRate` (numeric) - fraction of parameters in the ABCMCMC chain that were proposed and accepted.
* `nRegularizations` (integer) - number of regularizations performed on the covariance matrix for the moves proposed in the algorithm

## `checkFitWithPreviousExperiments` - ABC acceptance of currently sampled values given old data (Prior)
```
checkFitWithPreviousExperiments <- function(draws, objectiveFunction, delta)
```
This function tests the samples in `draws` with experimental data that have not been used to generate `draws`, and that are used to construct the variable `objectiveFunction`. The `objectiveFunction` is used to simualte the model with the `draws` as parameters, and compare the simulated data with experimental data. If the distances computed with `objectiveFunction` are below the ABC threshold `delta`, then the corresponding parameters in `draws` are kept. Otherwise, they are discarded.

**Input arguments**
* `draws` (numeric) - matrix of sampled values (to be filtered)
* `objectiveFunction` (function) - function that, given a (vectorial) parameter as input, simulated the model and outputs the distance between experimental data and data simulated from the model with the parameter provided in input
* `delta` (numeric) - acceptance threshold

**Output** (numeric) 
Filtered subset (matrix) of acceptable parameter draws

***
# HERE
***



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

