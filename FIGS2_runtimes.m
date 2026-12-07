
%% Figure S2: Different run times

set(groot, 'DefaultLineLineWidth', 1)
set(groot, 'DefaultAxesFontSize', 9)
set(groot, 'DefaultTextFontSize', 10)
set(groot, 'DefaultLegendFontSize', 7)

fntsz = 12;

my_colors = [
    1 0.6 0.4; % Red - Failure
    0.4 0.9 1; % Blue - Steering
    0.4 1 0.6; % Green - Elimination
    1 0.6 0.4; % Red - Failure
    ];

lambda = 0.3;
gamma = 0.7;

params = FUN_default_params(lambda, gamma);

params.threshold = 10^(-3);

phiV_range = 10.^(-10.4:0.2:-7); 
phi_ratio_range = 10.^(-6:0.25:-0.2); 

fig = figure('Units','inches', 'Position', [5, 5, 7, 3]);

% Panel A
load('../results/mat_hI_03R_07K_720.mat');

ax(1) = subplot(1,2,1);
imagesc(log10(phi_ratio_range), log10(phiV_range), squeeze(mat_outcomes(:,:,5)));
colormap(ax(1),my_colors)
xlabel('Ratio of adsorption rate \phi_A / \phi_V');
ylabel('B_v Adsorption rate \phi_V (g h^{-1})');
title('30 days')
axis xy;
clim([1 4]);
colorbar off; 
text(-0.25, 1.05, '(A)', 'Units', 'normalized');
text(0.4, 0.3,'Failure','Units', 'normalized')
text(0.4, 0.8,'Steering','Units', 'normalized')
text(0.4, 0.96,'Elimination','Units', 'normalized')

% Format y-axis
ylabs = compose("%.2g", phiV_range);

sparse_ylabs = strings(size(ylabs)); 
sparse_ylabs(3:5:end) = ylabs(3:5:end);

yticks(log10(phiV_range));
yticklabels(sparse_ylabs);

% Format x-axis
xlabs = compose("%.0e",phi_ratio_range);
sparse_xlabs = strings(size(xlabs)); 
sparse_xlabs(1:4:end) = xlabs(1:4:end);
sparse_xlabs(end) = xlabs(end);

xticks(log10(phi_ratio_range));
xticklabels(sparse_xlabs);

% Panel B
load('../results/mat_hI_03R_07K_7200.mat');

ax(2) = subplot(1,2,2);
imagesc(log10(phi_ratio_range), log10(phiV_range), squeeze(mat_outcomes(:,:,5)));
colormap(ax(2),my_colors)
xlabel('Ratio of adsorption rate \phi_A / \phi_V');
ylabel('B_v Adsorption rate \phi_V (g h^{-1})');
title('300 days')
axis xy;
clim([1 4]);
colorbar off; 
text(-0.25, 1.05, '(B)', 'Units', 'normalized');
text(0.4, 0.3,'Failure','Units', 'normalized')
text(0.4, 0.8,'Steering','Units', 'normalized')
text(0.4, 0.96,'Elimination','Units', 'normalized')

% Format y-axis
ylabs = compose("%.2g", phiV_range);

sparse_ylabs = strings(size(ylabs)); 
sparse_ylabs(3:5:end) = ylabs(3:5:end);

yticks(log10(phiV_range));
yticklabels(sparse_ylabs);

% Format x-axis
xlabs = compose("%.0e",phi_ratio_range);
sparse_xlabs = strings(size(xlabs)); 
sparse_xlabs(1:4:end) = xlabs(1:4:end);
sparse_xlabs(end) = xlabs(end);

xticks(log10(phi_ratio_range));
xticklabels(sparse_xlabs);
%%

exportgraphics(gcf, '../figures/FIGS2_runtimes.jpeg', ...
    'Width', 7, ...            % Target width
    'Height', 3, ...           % Target height
    'Units', 'inches', ...     % Units: 'inches', 'centimeters', or 'pixels'
    'Resolution', 600);        % Set resolution (DPI)
