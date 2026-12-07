%% Figure S1: Dynamics for full resistance for attenuated (phiA = 0)

% Define plotting parameters

panel_hor = -0.3;
set(groot, 'DefaultLineLineWidth', 1)
set(groot, 'DefaultAxesFontSize', 9)
set(groot, 'DefaultTextFontSize', 9)
set(groot, 'DefaultLegendFontSize', 8)

colors_n1 = [
    0.8660    0.3290         0;
    0.0660    0.4430    0.7450;
    0.9290    0.6940    0.1250;
    0.5210    0.0860    0.8190;
    0.2310    0.6660    0.1960;
    0.1840    0.7450    0.9370;
    0.8190    0.0150    0.5450;
    ];

% Define model paramaters

lambda = 0.3; % Relative growth rate r_A/r_V
gamma = 0.7;
params = FUN_default_params(lambda,gamma);
params.threshold = 10^(-3);

% Run pre-phage simulation

y0 = [10^4 1 0 params.sigma/params.deltaI]; % V,A,P,I
maxT_control = 500;

phiV = 10^7;
phiA = 10^7;

[t_control,y_control] = ode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), [0 maxT_control], y0);

y0 = y_control(end,:);
y0(3) = params.phageDose; 

% Phage treatment
maxT = 30*24;
phiV = 1*10^(-7);
phi_ratio = 0;
phiA = phiV*phi_ratio;

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), 0,maxT,y0,params.threshold,params,phiV,phiA,[]);

% Generate figure

fig = figure('Units','inches', 'Position', [5, 5, 7, 2]);

subplot(1,3,1)
plot(t_phage/24,y_phage,'LineWidth',2)
colororder(colors_n1);
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('Elimination')
ylim([10^(-1) 10^13])
xlim([0 maxT/24])
yticks([10^0 10^5 10^10])
legend('B_{V}','B_{A}','P','I', 'Location','southeast', 'IconColumnWidth',15)
legend box off
%lgd.IconColumnWidth = 15; 
text(panel_hor, 1.05, '(A)', 'Units', 'normalized');
text(0.95, 0.9, '\phi_V = 10^{-7} g h^{-1}', 'Units', 'normalized', 'HorizontalAlignment', 'right');

% Show steering

maxT = 60*24;
phiV = 2*10^(-8);
phi_ratio = 0;
phiA = phiV*phi_ratio;

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), 0,maxT,y0,params.threshold,params,phiV,phiA,[]);

subplot(1,3,2)
plot(t_phage/24,y_phage,'LineWidth',2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('Steering')
ylim([10^(-1) 10^13])
xlim([0 maxT/24])
yticks([10^0 10^5 10^10])
legend('B_{V}','B_{A}','P','I', 'Location','southeast','IconColumnWidth',15);
legend box off
text(panel_hor, 1.05, '(B)', 'Units', 'normalized');
text(0.95, 0.9, '\phi_V = 2\times10^{-8} g h^{-1}', 'Units', 'normalized', 'HorizontalAlignment', 'right');

% Show failure

maxT = 600*24;
phiV = 6*10^(-9);
phi_ratio = 0;
phiA = phiV*phi_ratio;

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), 0,maxT,y0,params.threshold,params,phiV,phiA,[]);

subplot(1,3,3)
plot(t_phage/24,y_phage,'LineWidth',2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('Failure')
ylim([10^(-1) 10^13])
xlim([0 maxT/24])
yticks([10^0 10^5 10^10])
legend('B_{V}','B_{A}','P','I', 'Location','southeast','IconColumnWidth',15)
legend box off
text(panel_hor, 1.05, '(C)', 'Units', 'normalized');
text(0.95, 0.9, '\phi_V = 6\times10^{-9} g h^{-1}', 'Units', 'normalized', 'HorizontalAlignment', 'right');
%%
exportgraphics(gcf, '../figures/FIGS1_full_res.pdf', ...
    'Width', 7, ...            % Target width
    'Height', 2, ...           % Target height
    'Units', 'inches', ...     % Units: 'inches', 'centimeters', or 'pixels'
    'Resolution', 300);        % Set resolution (DPI)
