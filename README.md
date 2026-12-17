# Bayesian Repulsive Mixture Modeling with Matérn Point Processes

This repository contains R code to reproduce the results of the main experiments presented in the following paper:

&nbsp;&nbsp; "Bayesian Repulsive Mixture Modeling with Matérn Point Processes" by Hanxi Sun, Minhyeok Kim, Boqian Zhang, and Vinayak Rao.

## Introduction

We propose a Bayesian mixture model with repulsion between mixture components, which reduces overlapping or redundant clusters, and aids interpretability. Our modeling approach introduces repulsion via a generalized Matérn type-III process: a dependent sequential thinning scheme applied to a latent, zero-truncated Poisson point process. We derive the joint density of the data and the latent thinned and surviving events with respect to a fixed reference measure. This yields a simple Metropolis-within-Gibbs sampler that targets the exact posterior and exploits the latent Poisson structure of the thinned events, avoiding reversible-jump moves and intractable normalizing constants.

## Contents

The files and folders in this repository are described below:

- The file `install.R` installs all R packages required to reproduce the results of the main experiments.

- The folder `mrmm` contains the source code implementing the Metropolis-within-Gibbs sampler (Algorithm 3) used to perform posterior inference for Matérn repulsive mixture models.

- The folder `data` contains the datasets analyzed in the main experiments: (i) the perturbed Gaussian mixture dataset and (ii) the Chicago 2019 homicide dataset.

- The folder `experiments` contains R and R Markdown files for reproducing the results of the main experiments:

  * The subfolder `helper` contains experiment-specific helper functions.

  * `real_galaxy_rate.R` reproduces Figure 2 (Section 4.1).

  * `syn_miller.Rmd` reproduces Figure 3 and Table 1 (Section 4.2).

  * `real_galaxy.Rmd` reproduces Figure 4 and Table 2 (Section 4.3).

  * `real_chicago.Rmd` reproduces Figure 5 and Table 3 (Section 4.4).
