%% Figure: Dynamics of phage treatment outcomes 
% Simulation times were chosen to get to equilbrium.

%% Define parameters 
% Define plotting parameters

fntsz_panel = 9;
fntsz_legend = 7;
panel_hor = -0.2;
set(groot, 'DefaultLineLineWidth', 1)
set(groot, 'DefaultAxesFontSize', 8)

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

lambda = 0.3; % Relative growth rate 
gamma = 0.7; % Relative immune clearance rate

params = FUN_default_params(lambda, gamma);
params.threshold = 10^(-3); % Extinction threshold

% Run pre-phage simulation
y0 = [10^4 1 0 params.sigma/params.deltaI]; % V,A,P,I
maxT_control = 200;

phiV = 10^7;
phiA = 10^7;

[t_control,y_control] = ode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), [0 maxT_control], y0);

% Set up initial conditions for simulations with phage dose.
y0 = y_control(end,:);
y0(3) = params.phageDose; 

% Optional: Visualize pre-phage simulation
% figure;
% plot(t_control, y_control)
% set(gca,'yscale','log')
% xlabel('Time (d)')
% ylabel('Densities (g^{-1})')
% legend('B_V','B_A','V','I')

%% Run simulations

% Show elimination for high phi_V

maxT_clear = 30*24; % 30 days
phiV = 1*10^(-7);
phi_ratio = 0.01;
phiA = phiV*phi_ratio;

[t_phage_cleared,y_phage_cleared] = myode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), 0,maxT_clear,y0,params.threshold,params,phiV,phiA,[]);

% Show suppression of mutant

maxT_fail = 30*24; % 30 days
phiV = 2*10^(-9);
phi_ratio = 0.6;
phiA = phiV*phi_ratio;

[t_phage_fail,y_phage_fail] = myode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), 0,maxT_fail,y0, params.threshold,params,phiV,phiA,[]);

% Show long-term coexistence

maxT_coexist = 300*24; % 300 days
phiV = 2*10^(-9);
phi_ratio = 0.00001;
phiA = phiV*phi_ratio;

[t_phage_coexist,y_phage_coexist] = myode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), 0,maxT_coexist,y0,params.threshold,params,phiV,phiA,[]);

% Show steering

maxT_steer = 60*24; % 60 days
phiV = 6*10^(-9);
phi_ratio = 0.01;
phiA = phiV*phi_ratio;

[t_phage_steer,y_phage_steer] = myode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), 0,maxT_steer,y0,params.threshold,params,phiV,phiA,[]);

%% Figure

figure('Units','inches', 'Position', [5, 5, 7, 5]);

subplot(2,2,1)
plot(t_phage_cleared/24,y_phage_cleared,'LineWidth',2)
colororder(colors_n1);
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('Elimination')
ylim([10^(-3) 10^16])
xlim([0 maxT_clear/24])
yticks([10^0 10^5 10^10])
lg = legend('B_{V}','B_{A}','P','I', 'Location','southeast', 'FontSize', fntsz_legend);
lg.ItemTokenSize(1) = 20;
legend boxoff
text(panel_hor, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz_panel);
hold on;
plot(maxT_clear*0.05/24, 10^(15),'ok', 'MarkerFaceColor','black','HandleVisibility', 'off','MarkerSize',4);
hold off

subplot(2,2,2)
plot(t_phage_fail/24,y_phage_fail,'LineWidth',2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('Treatment failure - No competitive release')
ylim([10^(-3) 10^16])
xlim([0 maxT_fail/24])
yticks([10^0 10^5 10^10])
lg = legend('B_{V}','B_{A}','P','I', 'Location','southeast', 'FontSize', fntsz_legend,'NumColumns', 2);
lg.ItemTokenSize(1) = 20;
legend boxoff
text(panel_hor, 1.05, '(B)', 'Units', 'normalized','FontSize',fntsz_panel);
%text(0.95, 0.95, '\phi_V = 2 \times 10^{-9} g h^{-1}', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
%text(0.95, 0.9, '\phi_A = 0.6 \phi_V', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
hold on;
plot(maxT_fail*0.05/24, 10^(15), '^k', 'MarkerFaceColor','black','HandleVisibility', 'off','MarkerSize',4);
hold off

subplot(2,2,3)
plot(t_phage_coexist/24,y_phage_coexist,'LineWidth',2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('Treatment failure - Coexistence of B_V and B_A')
ylim([10^(-3) 10^16])
yticks([10^0 10^5 10^10])
lg = legend('B_{V}','B_{A}','P','I', 'Location','southeast', 'FontSize', fntsz_legend);
lg.ItemTokenSize(1) = 20;
legend boxoff
text(panel_hor, 1.05, '(C)', 'Units', 'normalized','FontSize',fntsz_panel);
%text(0.95, 0.95, '\phi_V = 2 \times 10^{-9} g h^{-1}', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
%text(0.95, 0.89, '\phi_A = 10^{-5} \phi_V', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
hold on;
plot(maxT_coexist*0.05/24, 10^(15), 'vk', 'MarkerFaceColor','black','HandleVisibility', 'off', 'MarkerSize',4);
hold off

subplot(2,2,4)
plot(t_phage_steer/24,y_phage_steer,'LineWidth',2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('Steering')
ylim([10^(-3) 10^16])
xlim([0 maxT_steer(end)/24])
yticks([10^0 10^5 10^10])
lg = legend('B_{V}','B_{A}','P','I', 'Location','southeast', 'FontSize', fntsz_legend);
lg.ItemTokenSize(1) = 20;
legend boxoff
text(-0.15, 1.05, '(D)', 'Units', 'normalized','FontSize',fntsz_panel);
%text(0.95, 0.95, '\phi_V = 6 \times 10^{-9} g h^{-1}', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
%text(0.95, 0.9, '\phi_A = 0.01 \phi_V', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
hold on;
plot(maxT_steer*0.05/24, 10^(15), 'sk', 'MarkerFaceColor','black','HandleVisibility', 'off','MarkerSize',4);
hold off

%%
exportgraphics(gcf, '../figures/test.tiff', ...
    'Width', 7, ...            % Target width
    'Height', 5, ...           % Target height
    'Units', 'inches', ...     % Units: 'inches', 'centimeters', or 'pixels'
    'Resolution', 1000);        % Set resolution (DPI)

