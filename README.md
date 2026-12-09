# README

Date: 2026-12-07

Analysis and figures for "Phage-enabled competitive release steers pathogenic bacteria to reduced virulence" by Julie Pourtois, Jacopo Marchi and Joshua Weitz. Code in Matlab. 

# Versions and package dependencies 

## Matlab
MATLAB_R2025b (The MathWorks, Inc. (2025). MATLAB version: 25.2.0.3055257 (R2025b) Update 2. Natick, Massachusetts.)

Parallel Computing Toolbox

# Scripts
## Analysis
analysis.m - generates results for FIG 3, FIG4D, FIGS2, FIGS3, FIGS5 and stores them in subfolder.

## Figures
FIG2_dynamics.m\ 
FIG3_outcomes.m\
FIG4_heterogeneity.m 

## Supplementary figures
FIGS1_full_resistance.m\
FIGS2_runtimes.m\
FIGS3_variable_densities.m\
FIGS4_sensitivities.m\
FIGS5_nInfected.m

## Functions
FUN_default_params.m

FUN_analytical_max.m\
FUN_cond_ext.m\
FUN_cond_inv.m

FUN_ODE_VAPI.m\
FUN_ODE_VnAPI.m\
FUN_ODE_VAnEPI.m\
myode45.m

FUN_simulate_phi.m\
FUN_simulate_phi_parallel.m\
FUN_simulate_phi_nE_parallel.m


