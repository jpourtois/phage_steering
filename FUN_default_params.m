% Define default parameters

function params = FUN_default_params(lambda, gamma)

% Simulation parameters
params.threshold = 0; % Extinction threshold
params.phageDose = 10^6; % Initial phage dose

% Model parameters
params.lambda = lambda; % Relative growth rate
params.gamma = gamma; % Relative immune clearance rate

params.rV = 1; % Growth rate of virulent bacteria (Per hour)
params.rA = params.rV*params.lambda; % Growth rate of attenuated bacteria (Per hour)

params.muA = 5*10^(-8); % Mutation rate (Per hour)
params.K = 5*10^9; % Carrying capacity (Per g)

params.phiV = 6.7e-08; % Adsorption rate to virulent bacteria (g per hour)
params.phiA = params.phiV*params.lambda; % Adsorption rate to attenuated bacteria (g per hour)
params.hP = 1.5*10^7; % Half saturation constant, phage 

params.kappaV = 3.7*10^(-7);% 2e-07; % Immune clearance rate of virulent bacteria (per hour)
params.kappaA = params.kappaV*params.gamma; % Immune clearance rate of attenuated bacteria (per hour)
params.hK = 4*10^5; %4.1*10^7; % Half saturation constant of immune clearance

params.beta = 100; % Burst size

params.sigma = 2.25*10^5; % Basal rate of neutrophil recruitment
params.alphaV = 9; % Immune activation by virulent bacteria
params.alphaA = params.alphaV*params.gamma; % Immune activation by attenuated bacteria

params.hI = 10^7; % Half saturation constant of immune activation

params.deltaV = 0.007; % Virulent bacterial death rate (per hour)
params.deltaA = params.deltaV*params.lambda; % Attenuated bacterial death rate (per hour)

params.deltaP = 0.07; % Phage decay rate (per hour)
params.deltaI = 0.0833; % Immune cell death rate (per hour)

% Model with n infected classes
params.etaV = 1; % Lysis rate of virulent bacteria
params.etaA = params.etaV*lambda; % Lysis rate of attenuated bacteria

