%% Strong immune system, low growth/low killing, lambda mod = 1.01

fntsz = 12;

my_colors = [
    1 0.6 0.4; % Red - Failure
    0.4 0.9 1; % Blue - Steering
    0.4 1 0.6; % Green - Elimination
    1 0.6 0.4; % Red - Failure
    ];

lambdaR = 0.3;

params = FUN_default_params(lambdaR);

params.lambdaK = 0.7;
params.hK = 4*10^5; % Low hK to have density dependent immunity
params.kappaV = 3.7*10^(-7); % Strong immune system
params.kappaA = params.kappaV*params.lambdaK;
params.alphaA = params.alphaV*params.lambdaK;

params.threshold = 10^(-3);

phiV_range = 10.^(-10.4:0.2:-7); %10.^(-8:0.05:-7);
phi_ratio_range = 10.^(-6:0.25:-0.2) ;%0.05:0.025:0.5;

params.maxT = 100000;
%%
tic;

mat_hI_lR_lK = FUN_simulate_phi(params,phiV_range, phi_ratio_range);

elapsed_series = toc;

%%
tic;

mat_hI_lR_lK_parallel = FUN_simulate_phi_parallel(params,phiV_range, phi_ratio_range);

elapsed_parallel = toc;
