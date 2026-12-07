% Define plotting parameters

fntsz = 14;
set(groot, 'DefaultLineLineWidth', 2)
set(groot, 'DefaultAxesFontSize', 14)

colors_n1 = [
    0.8660    0.3290         0;
    0.0660    0.4430    0.7450;
    0.9290    0.6940    0.1250;
    0.5210    0.0860    0.8190;
    0.2310    0.6660    0.1960;
    0.1840    0.7450    0.9370;
    0.8190    0.0150    0.5450;
    ];

my_colors = [
    1 0.6 0.4; % Red - Failure
    0.4 0.9 1; % Blue - Steering
    0.4 1 0.6; % Green - Elimination
    1 0.6 0.4; % Red - Failure
    ];

%%
lambda = 0.3;
gamma = 0.7;

params = FUN_default_params(lambda, gamma);

params.T = 10^3; % Outcome threshold for analytical

load('../results/mat_hI_03R_07K_200000_nI.mat')

phiV_range = 10.^(-10.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2) ;

% Calculate minimum phi_V 
params.T = 10^(-3);
phi_ratio_range_analytical = 10.^(-6:0.001:-0.2);
params.phi_ratio = phi_ratio_range_analytical;
params.phi_ratio = params.phi_ratio(params.phi_ratio < lambda);
cond_inv = FUN_cond_inv(params);
cond_ext = FUN_cond_ext(params);
[min_phiV,indx] = FUN_analytical_max(params);

% Limit result to valid range for approximation
phi_limit = (params.rV - params.deltaV)/params.hP;
params.phi_ratio = params.phi_ratio(min_phiV < phi_limit);
min_phiV = min_phiV(min_phiV < phi_limit);

figure;
ax(1) = subplot(1,1,1);
imagesc(log10(phi_ratio_range), log10(phiV_range), squeeze(mat_outcomes(:,:,5)));
colormap(ax(1),my_colors)
xlabel('Adsorption rate ratio \phi_A / \phi_V');
ylabel('B_v Adsorption rate \phi_V (g h^{-1})');
axis xy;
clim([1 4]);
%text(-0.25, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz);
colorbar off; 
text(0.1, 0.2,'Failure','Units', 'normalized', 'FontSize',fntsz+2)
text(0.6, 0.4,'Steering','Units', 'normalized', 'FontSize',fntsz+2)
text(0.4, 0.96,'Elimination','Units', 'normalized', 'FontSize',fntsz)

hold on

plot(log10(params.phi_ratio),log10(min_phiV),'LineWidth',2, 'Color','black')
hold off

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
%xtickformat('%.2e');

