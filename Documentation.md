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


# Cite

## Original work

This repository (https://github.com/icpm-kth/uqsa) is a continued development of the methodology presented in the paper:
```
Eriksson, Olivia and Jauhiainen Alexandra et al. "Uncertainty quantification, propagation and characterization by 
Bayesian analysis combined with global sensitivity analysis applied to dynamical intracellular pathway models." 
Bioinformatics 35.2 (2019): 284-292.
```
The original code for that paper can be found at: https://github.com/alexjau/uqsa.

The demo UQ.ipynb was presented in Figure 5c of the paper
```
Eriksson, Olivia et al. "Combining hypothesis- and data-driven neuroscience modeling in FAIR workflows", 
eLife (2022), 11:e69013 DOI: https://doi.org/10.7554/eLife.69013
```
 

## Data references

The experimental data for the AKAP79 and AKAR4 models are from the publication:
```
Church, Timothy W., et al. "AKAP79 enables calcineurin to directly suppress protein kinase A activity." 
Elife 10 (2021): e68164.
```
and described in detail in the SBtab files of the AKAP79 and AKAR4 model folders.

The experimental data for the CaMKII model are extracted from the following references:
```
Stemmer PM, Klee CB. Biochemistry. 1994;33(22):6859-6866 (phenotype 1, 3 and 4)
```
```
O'Donnell SE et al. Proteins. 2011;79(3):765-786 (phenotype 2)
```
and described in detail in the SBtab files of the CaMKII model folder.



## Model references

The AKAP79 model is from
```
Church, Timothy W., et al. "AKAP79 enables calcineurin to directly suppress protein kinase A activity." 
Elife 10 (2021): e68164.`

```
which was modified from:
```
Buxbaum JD, Dudai Y. 1989. "A quantitative model for the kinetics of cAMP-dependent protein kinase (type II) 
activity. Long-term activation of the kinase and its possible relevance to learning and memory." 
The Journal of Biological Chemistry 264:9344–9351.
```

The CaMKII model is from 
```
Nair, A. G., Gutierrez-Arenas, O., Eriksson, O., Jauhiainen, A., Blackwell, K. T., & Kotaleski, J. H. (2014).
"Modeling intracellular signaling underlying striatal function in health and disease." Progress in molecular
biology and translational science, 123, 277-304.
```

# Import model and data from an SBtab file into R

The R package `uqsa` imports systems biology models and corresponding data stored in [SBtab](https://www.sbtab.net) files. SBtab is a table format for system biology. An SBtab Document is a set of tables that represent reactions, compounds, parameters, and measured data that correspond to simulations of the model under certain input conditions and initial values. Models can be automatically interconverted between the SBtab format and other modelling formats, such as SBML. For more information about SBtab please refer to [the official git repository](https://github.com/tlubitz/SBtab).

An SBtab document is a collection of [tsv](https://en.wikipedia.org/wiki/Tab-separated_values) files, each containing different information about model and data. All the .tsv files must be located in the same directory. In the following, `SBtabDir` denotes a character variable containing the path of the directory with the SBtab files. 

## R-functions

The [icpm-kth/SBtabVFGEN] package has functions to import a model with the data into R datastructures:

```R
remotes::install_github("icpm-kth/SBtabVFGEN")
```

and once it is installed:

```R
model.tsv <- dir(pattern="[.]tsv$")
model.tab <- SBtabVFGEN::sbtab_from_tsv(model.tsv)
experiments <- SBtabVFGEN::sbtab.data(model.tab)
```

The `experiments` variable is a list, each member (itself a list), describes a simulation experiment. Each experiment may result in one or more calls to the simulator (in C this amounts to resetting the driver of the chosen solver). An experiment has the properties:

|item|type|meaning|
|---:|:------:|:---|
|input|numeric vector|known input parameters|
|initialTime|numeric vector|a scalar time $t_0$ |
|initialState|numeric vector|initial state $x_0$ of the ode $\dot x = f(x(t),t,p=c(k,u))$, $x(t_0)=x_0$ |
|outputTimes|numeric vector|a time vector that corresponds to when measurements were taken|
|outputValues|data.frame|the values of the data at the above outputTimes|
|errorValues|data.frame|an indication of the measurement error/noise|
|events|list|a sudden transformation event|

### Scheduled Events

an experiment can contain sudden events, in *systems biology* this is useful to describe experiments that include an intervention at a specified time (activation, silencing, stimulus, action potential, etc.), these events happen much faster than the system dynamics and modelling them exactly would slow down the solver dramatically. In the case of an event at $t$, the solver is stopped, a linear (or affine) transformation to the current state $x(t)$ and parameters is applied (but in C):

$$ x(t) := A x(t) + b $$
(this is an assignment, not a mathematical equality, there is a discontinuity if $A$ and $b$ have non-trivial values)

Each `experiment[[i]]$event` has this structure:

- `experiment[[1]]$event`
    + `time` (a numeric vector, the event scheudule)
    + `tf` (a list with two items, both affine transformations)
        + `state` (the state transformation)
            + `A` (a three dimensional array, where the third dimension corresponds to the time)
            + `b` (a three dimensional array, with the second dimension always being 1, and third as long as the time vector)
        + `param` (the parameter transformation)
            + `A` (a three dimensional array, where the third dimension corresponds to the time)
            + `b` (a three dimensional array, with the second dimension always being 1, and third as long as the time vector)
- `experiment[[2]]$event`
    + [...]
- `experiment[[3]]$event`
    + [...]

same type of content for each experiment.

### GaussianMeasurement errors

For Gaussian noise, `errorValues` can be the standard deviation of the mean. the data frame has the same shape and names as the output values. The usual way to write this somewhere is typically

```
outputValues ± errorValues
```

For other error models the user can decide what kind of values are useful and use them in their custom scroing functions.

### The model itself

If you need the model as an ordinary differential equation (compatible with deSolve):

```R
model.tsv <- dir(pattern="[.]tsv$")
model.tab <- SBtabVFGEN::sbtab_from_tsv(model.tsv)
SBtabVFGEN::sbtab_to_vfgen(model.tab,cla=FALSE)
```
this will write a file called MODEL.vf, which encodes the model as an ODE. This file is compatible with the [vfgen](https://warrenweckesser.github.io/vfgen/) tool; it creates code in many languages from this vf file. Alternatively, you can use our tool: [icpm-kth/RPN-derivative] which contains a shell script [ode.sh](icpm-kth/RPN/derivative/sh/ode.sh), this script uses either the derivative binary from RPN-derivative, [maxima](https://maxima.sourceforge.io/), or [yacas](https://yacas.readthedocs.io/en/latest/) to claculate analytical derivatives for the jacobian function (vfgen uses the [ginac](https://www.ginac.de/) library).

```sh
$ git clone https://github.com/icpm-kth/RPN-derivative.git
$ cd RPN-derivative
$ sh/ode.sh -R --maxima MODEL.vf 
```

Note: `ode.sh` is compatible with the same vf files from SBtabVFGEN.

Maxima needs to be installed for this backend to work.

Alternatively:

```sh
$ git clone https://github.com/icpm-kth/RPN-derivative.git
$ cd RPN-derivative
$ make && sudo make install
$ sh/ode.sh -R MODEL.vf 
```

which by default will use the derivative function. The R script created this way contains the functions that deSolve would need to simulate it,but also functions that return default initial values, default parameters, the parameter jacobian, output functions (a model of the measurements available for the system). In the same file, there is a `model` variable (named *model*) which contains the same functions but with anonymous names, e.g.: `model$jac()` is the jacobian function.

# Simulate Systems Biology Models

A fundamental task performed in our tool set is simulating the model (imported from an SBtab document), given different choices of initial states, parameters and inputs. But only the parameters will vary often, during ABC or MCMC in general as that is a parameter estimation task. For this reason we provide two closure generating functions:

- `simulate <- simulator.c(experiments, modelName, parMap = identity)`
- `simulate <- simulator.R(experiments, model, parMap = identity)`

Both return a function with the interface: `simulate(p)`, where `p` is a parameter matrix (each column is one parameter vector). The experiments to simulate, the model to use and how to transform the parameter vectors before passing them to the model are all implicit in `simulate`.

```R
modelName <- checkModel("muModel","myModel_gvf.c")
simulate <- simulator.c(experiments, modelName, parMap = exp)
p<-matrix(c(1,2,3),3,5)
yf<-simulate(p)
```
will return a list of the same length as experiments, with solutions at the outputTimes indicated in the experiments, for state variables and output functions:

```
yf[[1]]$func[i,j,k]
```

This is the value of the output function `i` for experiment `1`, at outputTimes[j], for parameter set `p[,k]`.

## R-functions

### ``runModel``

Simulate an Experiment using an ODE Model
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

### ``checkModel`` 

Find the simulation file for a given model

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


### `makeObjective` 

Creates Objective functions from ingredients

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

# Perform ABC Sampling of Model Parameters (via ABC-MCMC)

The Approximate Bayesian Computation Markov chain Monte Carlo (ABCMCMC) algorithm is implemented in our toolset in function `ABCMCMC`. In the ABCMCMC algorithm, parameters are proposed and used to simulate the model. The simulated data are then compared with the experimental data. Usually, not all the experimental data are used in this process. It is therefore interesting to check if a chain of sampled parameters is "in agreement" with another set of experimental data, which was not use to generate the ABCMCMC chain of samples. This can be performed with function `checkFitWithPreviousExperiments`.

## Prior
* **Loguniform**
* **Lognormal**

## Acceptance criteria
* **Distance function**
* **Acceptance probability**


## R-functions

### `ABCMCMC` 

Build a chain of parameters approximately distributed as the posterior distribution of model parameters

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

### `checkFitWithPreviousExperiments` 

ABC acceptance of currently sampled values given old data (Prior)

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

# Perform global sensitivity analysis (on the posterior sample)

## R-functions
