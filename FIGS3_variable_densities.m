
fntsz = 13;
x_panel = -0.25;

my_colors = [
    1 0.6 0.4; % Red - Failure
    0.4 0.9 1; % Blue - Steering
    0.4 1 0.6; % Green - Elimination
    1 0.6 0.4; % Red - Failure
    ];

% my_colors = [
%     161, 166, 180; % Red - Failure
%     148, 197, 204; % Blue - Steering
%     180, 210, 231; % Green - Elimination
%     161, 166, 180; % Red - Failure
%     ]./255;

lambda = 0.3;
gamma = 0.7;

params = FUN_default_params(lambda, gamma);

params.maxT = 100000;
params.threshold = 10^(-3);

phiV_range = 10.^(-10.4:0.2:-7); %10.^(-8:0.05:-7);
phi_ratio_range = 10.^(-6:0.25:-0.2) ;%0.05:0.025:0.5;

phiV_range = 10.^(-10.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2);

load('../results/mat_hI_03R_07K_200000_crop.mat')

fig = figure('Position', [500, 500, 900, 600]);

ax(1) = subplot(2,2,1);
imagesc(log10(phi_ratio_range), log10(phiV_range), squeeze(mat_outcomes(:,:,5)));
colormap(ax(1),my_colors)
xlabel('Ratio of adsorption rate \phi_A / \phi_V');
ylabel('B_v adsorption rate \phi_V (g h^{-1})');
axis xy;
clim([1 4]);
colorbar off; 
text(x_panel+0.05, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz-2);
text(0.1, 0.2,'Failure','Units', 'normalized', 'FontSize',fntsz)
text(0.6, 0.4,'Steering','Units', 'normalized', 'FontSize',fntsz)
text(0.4, 0.96,'Elimination','Units', 'normalized', 'FontSize',fntsz)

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

% Panel B
ax(2) = subplot(2,2,2);
imagesc(log10(phi_ratio_range), log10(phiV_range), log10(mat_outcomes(:,:,1) + 1));
axis xy;
xlabel('Ratio of adsorption rate \phi_A / \phi_V');
ylabel('B_v adsorption rate \phi_V (g h^{-1})');
%title('Virulent bacteria B_v (CFU g^{-1})')
colormap(ax(2),[[0.8 0.8 0.8];sky(40)])
%colormap(ax(2),[[0.8 0.8 0.8];parula(260)]) % Add grey for minimum value
c = colorbar;
ylabel(c,'Log10 Virulent bacteria B_v (CFU g^{-1})','Rotation',270);
%c.Title.String = 'Log10';
%c.Label.String = 'Log10 densities'
c.Limits = [-1, 10];
standard_ticks = get(c, 'Ticks');
standard_ticks(1) = -0.5;
standard_ticks(2) = 2;
c.Ticks = standard_ticks;

labels = string(c.TickLabels);
labels(1) = "Ex.";
c.TickLabels = labels;

text(x_panel, 1.05, '(B)', 'Units', 'normalized','FontSize',fntsz-2);

% Format y-axis
ylabs = compose("%.2g", phiV_range);

sparse_ylabs = strings(size(ylabs)); 
sparse_ylabs(5:10:end) = ylabs(5:10:end);

yticks(log10(phiV_range));
yticklabels(sparse_ylabs);
%ylim([-11 -7])

% Format x-axis
xlabs = compose("%.0e",phi_ratio_range);
sparse_xlabs = strings(size(xlabs)); 
sparse_xlabs(1:10:end) = xlabs(1:10:end);
sparse_xlabs(end) = xlabs(end);

xticks(log10(phi_ratio_range));
xticklabels(sparse_xlabs);
%xtickformat('%.2e');

% Panel C
ax(3) = subplot(2,2,3);
imagesc(log10(phi_ratio_range), log10(phiV_range), log10(mat_outcomes(:,:,2) + 1));
axis xy;
xlabel('Ratio of adsorption rate \phi_A / \phi_V');
ylabel('B_v adsorption rate \phi_V (g h^{-1})');
colormap(ax(3),[[0.8 0.8 0.8];sky(40)])
%colormap(ax(2),[[0.8 0.8 0.8];parula(260)]) % Add grey for minimum value
c = colorbar;
%c.Title.String = 'Log10';
ylabel(c,'Log10 Attenuated bacteria B_A (CFU g^{-1})','Rotation',270);
c.Limits = [-1, 10];
standard_ticks = get(c, 'Ticks');
standard_ticks(1) = -0.5;
standard_ticks(2) = 2;
c.Ticks = standard_ticks;

labels = string(c.TickLabels);
labels(1) = "Ex.";
c.TickLabels = labels;

text(x_panel, 1.05, '(C)', 'Units', 'normalized','FontSize',fntsz-2);

% Format y-axis
ylabs = compose("%.2g", phiV_range);

sparse_ylabs = strings(size(ylabs)); 
sparse_ylabs(5:10:end) = ylabs(5:10:end);

yticks(log10(phiV_range));
yticklabels(sparse_ylabs);
%ylim([-11 -7])

% Format x-axis
xlabs = compose("%.0e",phi_ratio_range);
sparse_xlabs = strings(size(xlabs)); 
sparse_xlabs(1:10:end) = xlabs(1:10:end);
sparse_xlabs(end) = xlabs(end);

xticks(log10(phi_ratio_range));
xticklabels(sparse_xlabs);
%xtickformat('%.2e');

% Panel D
ax(4) = subplot(2,2,4);
imagesc(log10(phi_ratio_range), log10(phiV_range), log10(mat_outcomes(:,:,3) + 1.1));
axis xy;
xlabel('Ratio of adsorption rate \phi_A / \phi_V');
ylabel('B_V adsorption rate \phi_V (g h^{-1})');

colormap(ax(4),[[0.8 0.8 0.8];sky(40)])
%colormap(ax(2),[[0.8 0.8 0.8];parula(260)]) % Add grey for minimum value
c = colorbar;
%c.Title.String = 'Log10';
ylabel(c,'Log10 Phages P (PFU g^{-1})','Rotation',270);
c.Limits = [-1, 12];
standard_ticks = get(c, 'Ticks');
standard_ticks(1) = -0.5;
standard_ticks(2) = 2;
c.Ticks = standard_ticks;

labels = string(c.TickLabels);
labels(1) = "Ex.";
%labels(2) = "";
c.TickLabels = labels;

text(x_panel, 1.05, '(D)', 'Units', 'normalized','FontSize',fntsz-2);

% Format y-axis
ylabs = compose("%.2g", phiV_range);

sparse_ylabs = strings(size(ylabs)); 
sparse_ylabs(5:10:end) = ylabs(5:10:end);

yticks(log10(phiV_range));
yticklabels(sparse_ylabs);
%ylim([-11 -7])

% Format x-axis
xlabs = compose("%.0e",phi_ratio_range);
sparse_xlabs = strings(size(xlabs)); 
sparse_xlabs(1:10:end) = xlabs(1:10:end);
sparse_xlabs(end) = xlabs(end);

xticks(log10(phi_ratio_range));
xticklabels(sparse_xlabs);
%xtickformat('%.2e');

exportgraphics(gcf, '../figures/FIGS3_variable_densities.png', ...
    'Width', 7, ...            % Target width
    'Height', 7/3*2, ...           % Target height
    'Units', 'inches', ...     % Units: 'inches', 'centimeters', or 'pixels'
    'Resolution', 600);        % Set resolution (DPI)
