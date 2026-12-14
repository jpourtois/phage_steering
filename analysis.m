%% Analysis for phase diagrams
% * Functions Required: FUN_default_params, FUN_simulate_phi, FUN_simulate_phi_parallel,
% FUN_simulate_phi_nE_parallel, FUN_ODE_VAPI, FUN_ODE_VAnEPI, myode45
%
% * All runtimes are given for a MacBook Pro with 14 cores.
% * Most analyses were run using parfor from the Parallel Computing Toolbox 
% but options to use a single core are available for most analyses.
% Results are stored in 'results' subfolder and accessed for figure
% generation.

%% Treatment outcomes after 30 days (Run time = ~ a few seconds)
% Immunocompetent host, extinction threshold included

lambda = 0.3; % Relative growth rate of attenuated bacteria
gamma = 0.7; % Relative clearance rate of attenuated bacteria

params = FUN_default_params(lambda, gamma);
params.threshold = 10^(-3); % Extinction threshold 

params.maxT = 720;
phiV_range = 10.^(-10.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2); 

mat_outcomes = FUN_simulate_phi(params,phiV_range, phi_ratio_range);

save('results/mat_hI_03R_07K_720.mat', 'mat_outcomes')

%% Treatment outcomes after 300 days (Run time = ~ a few seconds)
% Immunocompetent host, extinction threshold included

lambda = 0.3; % Relative growth rate of attenuated bacteria
gamma = 0.7; % Relative clearance rate of attenuated bacteria

params = FUN_default_params(lambda, gamma);
params.threshold = 10^(-3); % Extinction threshold 

params.maxT = 7200;
phiV_range = 10.^(-10.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2); 

% Multiple cores
mat_outcomes = FUN_simulate_phi_parallel(params,phiV_range, phi_ratio_range);

% Single core
% mat_outcomes = FUN_simulate_phi(params,phiV_range, phi_ratio_range);

save('results/mat_hI_03R_07K_7200.mat', 'mat_outcomes')

%% Treatment outcomes at equilibrium (Run time = ~ 1 minute), limited range for phi_V
% Immunocompetent host, extinction threshold included

lambda = 0.3; % Relative growth rate of attenuated bacteria
gamma = 0.7; % Relative clearance rate of attenuated bacteria

params = FUN_default_params(lambda, gamma);
params.threshold = 10^(-3); % Extinction threshold 

params.maxT = 200000;
phiV_range = 10.^(-10.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2); 

% Multiple cores
mat_outcomes = FUN_simulate_phi_parallel(params,phiV_range, phi_ratio_range);

% Single core
% mat_outcomes = FUN_simulate_phi(params,phiV_range, phi_ratio_range);

save('results/mat_hI_03R_07K_200000_crop.mat', 'mat_outcomes')

%% Treatment outcomes at equilibrium (Run time = ~ 1 minute), full range for phi_V
% Immunocompetent host, extinction threshold included

lambda = 0.3; % Relative growth rate of attenuated bacteria
gamma = 0.7; % Relative clearance rate of attenuated bacteria

params = FUN_default_params(lambda, gamma);
params.threshold = 10^(-3); % Extinction threshold 

params.maxT = 200000;
phiV_range = 10.^(-11.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2);

tic;

% Multiple cores
mat_outcomes = FUN_simulate_phi_parallel(params,phiV_range, phi_ratio_range);

% Single core
% mat_outcomes = FUN_simulate_phi(params,phiV_range, phi_ratio_range);

runtime = toc;

save('results/mat_hI_03R_07K_200000.mat', 'mat_outcomes')

%% Treatment outcomes for immunodeficient hosts at equilibrium (Run time = ~ 1 minute)
% Immunodeficient host, Extinction threshold included

lambda = 0.3; % Relative growth rate of attenuated bacteria
gamma = 0.7; % Relative clearance rate of attenuated bacteria

params = FUN_default_params(lambda, gamma);
params.threshold = 10^(-3); % Extinction threshold 

params.kappaV = 0.7*10^(-7); % Immunodeficient hosts
params.kappaA = params.kappaV*params.gamma;

params.maxT = 200000;
phiV_range = 10.^(-11.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2);

tic;

% Multiple cores
mat_outcomes = FUN_simulate_phi_parallel(params,phiV_range, phi_ratio_range);

% Single core
% mat_outcomes = FUN_simulate_phi(params,phiV_range, phi_ratio_range);

runtime = toc;

save('results/mat_lI_03R_07K_200000.mat', 'mat_outcomes')

%% Treatment outcomes for model with explicit infected cells (Run time = ~25 minutes)
% Close to equilbrium, extinction threshold included
% Limited phi_V range to manage runtime.

lambda = 0.3; % Relative growth rate of attenuated bacteria
gamma = 0.7; % Relative clearance rate of attenuated bacteria

params = FUN_default_params(lambda, gamma);
params.threshold = 10^(-3);
params.n = 5; % Number of infected classes

phiV_range = 10.^(-10.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2);

params.maxT = 200000;

tic;

mat_outcomes = FUN_simulate_phi_nE_parallel(params,phiV_range, phi_ratio_range);
runtime = toc;

save('results/mat_hI_03R_07K_200000_nI.mat', 'mat_outcomes')

