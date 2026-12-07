% Define plot parameters
set(groot, 'DefaultAxesFontSize', 12)
fntsz = 12;
mkrsz = 40;

my_colors = [
    1 0.6 0.4; % Red - Failure
    0.4 0.9 1; % Blue - Steering
    0.4 1 0.6; % Green - Elimination
    1 0.6 0.4; % Red - Failure
    ];

%% Immunocompetent hosts
% Define model parameters

lambda = 0.3; % Relative growth rate
gamma = 0.7; % Relative immune clearance rate

params = FUN_default_params(lambda, gamma);

params.T = 10^3; % Outcome threshold for analytical

% Calculate minimum phi_V analytically
phi_ratio_range_analytical = 10.^(-6:0.0001:-0.2);
params.phi_ratio = phi_ratio_range_analytical;
params.phi_ratio = params.phi_ratio(params.phi_ratio < lambda); % Theory limit on phi ratio
min_phiV = FUN_analytical_max(params);

% Limit result to valid phi range for approximation
phi_limit = (params.rV - params.deltaV)/params.hP;
params.phi_ratio = params.phi_ratio(min_phiV < phi_limit);
min_phiV = min_phiV(min_phiV < phi_limit);

% Load results
load('results/mat_hI_03R_07K_200000.mat')

% Phi ranges for heatmap
phiV_range = 10.^(-11.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2) ;

figure('Units','inches', 'Position', [5, 5, 10, 4]);

ax(1) = subplot(1,2,1);
imagesc(log10(phi_ratio_range), log10(phiV_range), squeeze(mat_outcomes(:,:,5)));
colormap(ax(1),my_colors)
xlabel('Adsorption rate ratio \phi_A / \phi_V');
ylabel('B_v adsorption rate \phi_V (g h^{-1})');
subtitle('Immunocompetent')
ax = gca;
ax.TitleHorizontalAlignment = 'right';
axis xy;
clim([1 4]);
text(-0.25, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz);
colorbar off; 
text(0.15, 0.25,'Failure','Units', 'normalized', 'FontSize',fntsz+2)
text(0.6, 0.45,'Steering','Units', 'normalized', 'FontSize',fntsz+2)
text(0.35, 0.97,'Elimination','Units', 'normalized', 'FontSize',fntsz +1)
text(0.2, 0.8,'Analytical theory','Units', 'normalized', 'FontSize',fntsz)

hold on;

% Markers for corresponding time series
scatter(log10(0.01), log10(0.93*10^(-7)), mkrsz, 'ok', 'MarkerFaceColor','black');
scatter(log10(0.01), log10(6*10^(-9)), mkrsz + 10, 'sk', 'MarkerFaceColor','black');
scatter(log10(0.6 - 0.05), log10(2*10^(-9)), mkrsz, '^k', 'MarkerFaceColor','black');
scatter(log10(10^(-5)), log10(2*10^(-9)), mkrsz, 'vk', 'MarkerFaceColor','black');

% Theory line
plot(log10(params.phi_ratio),log10(min_phiV),'LineWidth',2, 'Color','black')

hold off;

% Format y-axis
ylabs = compose("%.2g", phiV_range);

sparse_ylabs = strings(size(ylabs)); 
sparse_ylabs(5:10:end) = ylabs(5:10:end);

yticks(log10(phiV_range));
yticklabels(sparse_ylabs);

% Format x-axis
xlabs = compose("%.0e",phi_ratio_range);
sparse_xlabs = strings(size(xlabs)); 
sparse_xlabs(1:10:end) = xlabs(1:10:end);
sparse_xlabs(end) = xlabs(end);

xticks(log10(phi_ratio_range));
xticklabels(sparse_xlabs);

%% Immunodeficient hosts

% Define model parameters
lambda = 0.3;
gamma = 0.7; 
params = FUN_default_params(lambda, gamma);

params.T = 10^(3); % Extinction threshold for analytical
params.kappaV = 0.7*10^(-7); % Low immune clearance rate
params.kappaA = params.kappaV*params.gamma;

phiV_range = 10.^(-11.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2);

% Calculate minimum phi_V 
phi_ratio_range_analytical = 10.^(-6:0.001:-0.2);
params.phi_ratio = phi_ratio_range_analytical;
params.phi_ratio = params.phi_ratio(params.phi_ratio < 0.3);
[min_phiV,indx] = FUN_analytical_max(params);

% Limit result to valid range for approximation
phi_limit = (params.rV - params.deltaV)/params.hP;
params.phi_ratio = params.phi_ratio(min_phiV < phi_limit);
min_phiV = min_phiV(min_phiV < phi_limit);

load('results/mat_lI_03R_07K_200000.mat')

ax(2) = subplot(1,2,2);
imagesc(log10(phi_ratio_range), log10(phiV_range), squeeze(mat_outcomes(:,:,5)));
colormap(ax(2),my_colors)
xlabel('Adsorption rate ratio \phi_A / \phi_V');
ylabel('B_v adsorption rate \phi_V (g h^{-1})');
subtitle('Immunodeficient')
ax = gca;
ax.TitleHorizontalAlignment = 'right';
axis xy;
clim([1 4]);
text(-0.25, 1.05, '(B)', 'Units', 'normalized','FontSize',fntsz);
colorbar off; 
text(0.1, 0.2,'Failure','Units', 'normalized', 'FontSize',fntsz+2)
text(0.6, 0.4,'Steering','Units', 'normalized', 'FontSize',fntsz+2)
text(0.2, 0.8,'Analytical theory','Units', 'normalized', 'FontSize',fntsz)

hold on;

plot(log10(params.phi_ratio),log10(min_phiV),'LineWidth',2, 'Color','black')

hold off;

% Format y-axis
ylabs = compose("%.2g", phiV_range);

sparse_ylabs = strings(size(ylabs)); 
sparse_ylabs(5:10:end) = ylabs(5:10:end);

yticks(log10(phiV_range));
yticklabels(sparse_ylabs);

% Format x-axis
xlabs = compose("%.0e",phi_ratio_range);
sparse_xlabs = strings(size(xlabs)); 
sparse_xlabs(1:10:end) = xlabs(1:10:end);
sparse_xlabs(end) = xlabs(end);

xticks(log10(phi_ratio_range));
xticklabels(sparse_xlabs);



