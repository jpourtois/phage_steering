% Model parameters
lambda = 0.3;
gamma = 0.7;

params = FUN_default_params(lambda, gamma);

params.threshold = 10^(-3);
threshold = 10^(-3);
params_reset = params; % Save params to reset after each simulation

% Plotting parameters
fntsz = 12;
colors_n1 = [0.0660    0.4430    0.7450;
    0.8660    0.3290         0;
    0.9290    0.6940    0.1250;
    0.5210    0.0860    0.8190;
    0.2310    0.6660    0.1960;
    0.1840    0.7450    0.9370;
    0.8190    0.0150    0.5450;
    ];

linestyle_n1 = '-';

colors_n2 = [
    0.8660    0.3290         0;
    0.0660    0.4430    0.7450;
    0.0660    0.4430    0.7450;
    0.9290    0.6940    0.1250;
    0.5210    0.0860    0.8190;
    0.2310    0.6660    0.1960;
    0.1840    0.7450    0.9370;
    0.8190    0.0150    0.5450;
    ];

linestyle_n2 = ["-","--",":","-","-"];

phase_colors = [
    1 0.6 0.4; % Red - Failure
    0.4 0.9 1; % Blue - Steering
    0.4 1 0.6; % Green - Elimination
    1 0.6 0.4; % Red - Failure
    ];

panel_ver = 1.05;
panel_hor = -0.22;

%% Two attenuated mutants, one that grows faster than the other

params.n = 2;
y0 = [10 0 0 0 0];

maxT_control = 500;
phiV = 10^7;
phiA = 10^7;

[t_control,y_control] = ode45(@(t,y) FUN_ODE_VnAPI(t,y,params,phiV,phiA), [0 maxT_control], y0);

y0 = y_control(end,:);
y0(4) = params.phageDose;

maxT = 250*24;
phiV = 2*10^(-9);
phi_ratio = 0.0001;
params.rA = [0.3; 0.6]; % Growth rates
params.deltaA = params.deltaV.*params.rA; % Adjust death rates
phiA = [phiV*phi_ratio; phiV*phi_ratio];

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VnAPI(t,y,params,phiV,phiA), 0,maxT,y0,threshold,params,phiV,phiA,[]);

figure;

ax(2) = subplot(2,3,2);
plot(t_phage/24,y_phage,'LineWidth',2)
colororder(ax(2),colors_n2);
linestyleorder(ax(2),linestyle_n2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('Fast-growing B_{A2} is steered faster than B_{A1}','FontSize',fntsz)
xlim([0 maxT/24])
ylim([10^(-3) 10^14])
yticks([10^0 10^5 10^10])
legend('B_{V}','B_{A1}','B_{A2}','P','I', 'Location','southeast')
legend boxoff
text(panel_hor, panel_ver, '(B)', 'Units', 'normalized','FontSize',fntsz);
hold on;
scatter(maxT*0.05/24, 10^13, 70,'pentagramk','Filled','HandleVisibility', 'off');
scatter(maxT*0.1/24, 10^13, 'diamondk','Filled','HandleVisibility', 'off');
hold off

%% Two mutants, one that is killed slower than the other by the immune system

params = params_reset;
params.n = 2;
y0 = [10 0 0 0 0];

maxT_control = 500;
phiV = 10^7;
phiA = 10^7;

[t_control,y_control] = ode45(@(t,y) FUN_ODE_VnAPI(t,y,params,phiV,phiA), [0 maxT_control], y0);

y0 = y_control(end,:);
y0(4) = params.phageDose;

% Show steering, high phi_V, low phi_A
maxT = 250*24;
phiV = 2*10^(-9);
phi_ratio = 0.0001;
params.kappaA = [params.kappaV*0.7; params.kappaV*0.35];
params.alphaA = [params.alphaV*0.7; params.alphaV*0.35];
phiA = [phiV*phi_ratio; phiV*phi_ratio];

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VnAPI(t,y,params,phiV,phiA), 0,maxT,y0,threshold,params,phiV,phiA,[]);

ax(3) = subplot(2,3,3);
plot(t_phage/24,y_phage,'LineWidth',2)
colororder(ax(3),colors_n2);
linestyleorder(ax(3),linestyle_n2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('Immune clearance has limited effect on steering','FontSize',fntsz)
ylim([10^(-3) 10^14])
yticks([10^0 10^5 10^10])
legend('B_{V}','B_{A1}','B_{A3}','P','I', 'Location','southeast')
legend boxoff
text(panel_hor, panel_ver, '(C)', 'Units', 'normalized','FontSize',fntsz);
hold on;
scatter(maxT*0.05/24, 10^13, 70,'pentagramk','Filled','HandleVisibility', 'off');
scatter(maxT*0.1/24, 10^13, 'ok','Filled','HandleVisibility', 'off');
hold off


%% 

load('../results/mat_hI_03R_07K_200000.mat')
phiV_range = 10.^(-11.4:0.1:-7); 
phi_ratio_range = 10.^(-6:0.1:-0.2) ;

ax(4) = subplot(2,3,4);
imagesc(log10(phi_ratio_range), log10(phiV_range), squeeze(mat_outcomes(:,:,5)));
colormap(ax(4),phase_colors)
xlabel('Ratio of adsorption rate \phi_A / \phi_V');
ylabel('B_v Adsorption rate \phi_V (g h^{-1})');
axis xy;
clim([1 4]);
colorbar off; 
text(panel_hor, panel_ver, '(D)', 'Units', 'normalized','FontSize',fntsz);
text(0.1, 0.2,'Failure','Units', 'normalized', 'FontSize',fntsz)
text(0.6, 0.5,'Steering','Units', 'normalized', 'FontSize',fntsz)
text(0.4, 0.96,'Elimination','Units', 'normalized', 'FontSize',fntsz)

hold on
scatter(log10(0.00001), log10(2*10^(-9)), 'vk','Filled');
text(log10(0.00001), log10(3*10^(-9)), 'B_{A4}')
scatter(log10(0.6), log10(2*10^(-9)), '^k', 'Filled');
text(log10(0.2), log10(3*10^(-9)), 'B_{A5}')
scatter(log10(0.0001), log10(2*10^(-9)),70, 'pentagramk', 'Filled');
text(log10(0.0001), log10(3*10^(-9)), 'B_{A1}')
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

%% Two mutants, one that is more resistant than the other

params = params_reset;
params.n = 2;
y0 = [10 0 0 0 0];

phiV = 10^7;
phiA = 10^7;

maxT_control = 500;

[t_control,y_control] = ode45(@(t,y) FUN_ODE_VnAPI(t,y,params,phiV,phiA), [0 maxT_control], y0);

y0 = y_control(end,:);
y0(4) = params.phageDose;

maxT = 400*24;
phiV = 2*10^(-9);
phi_ratio = 0.0001;
phiA = [phiV*phi_ratio; phiV*0.00001];

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VnAPI(t,y,params,phiV,phiA), 0,maxT,y0,threshold,params,phiV,phiA,[]);

ax(5) = subplot(2,3,5);
plot(t_phage/24,y_phage,'LineWidth',2)
colororder(ax(5),colors_n2);
linestyleorder(ax(5),linestyle_n2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('B_{A4} prevents full steering of B_{A1}','FontSize',fntsz)
ylim([10^(-1) 10^14])
yticks([10^0 10^5 10^10])
legend('B_{V}','B_{A1}','B_{A4}','P','I', 'Location','southeast', 'NumColumns',2)
legend boxoff
text(panel_hor, panel_ver, '(E)', 'Units', 'normalized','FontSize',fntsz);
hold on;
scatter(maxT*0.05/24, 10^13, 70, 'pentagramk','Filled','HandleVisibility', 'off');
scatter(maxT*0.1/24, 10^13, 'vk','Filled','HandleVisibility', 'off');
hold off

%% Two mutants, one that is more resistant than the other

params = params_reset;
params.n = 2;
y0 = [10 0 0 0 0];

phiV = 10^7;
phiA = 10^7;

maxT_control = 500;

[t_control,y_control] = ode45(@(t,y) FUN_ODE_VnAPI(t,y,params,phiV,phiA), [0 maxT_control], y0);

y0 = y_control(end,:);
y0(4) = params.phageDose;

% Show steering, high phi_V, low phi_A
maxT = 400*24;
phiV = 2*10^(-9);
phiA = [phiV*0.0001; phiV*0.6];

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VnAPI(t,y,params,phiV,phiA), 0,maxT,y0,threshold,params,phiV,phiA,[]);

ax(6) = subplot(2,3,6);
plot(t_phage/24,y_phage,'LineWidth',2)
colororder(ax(6),colors_n2);
linestyleorder(ax(6),linestyle_n2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
subtitle('B_{A1} is steered in the presence of B_{A5}','FontSize',fntsz)
ylim([10^(-1) 10^14])
yticks([10^0 10^5 10^10])
legend('B_{V}','B_{A1}','B_{A5}','P','I', 'Location','southeast')
legend boxoff
text(panel_hor, panel_ver, '(F)', 'Units', 'normalized','FontSize',fntsz);
hold on;
scatter(maxT*0.05/24, 10^13, 70, 'pentagramk','Filled','HandleVisibility', 'off');
scatter(maxT*0.1/24, 10^13, '^k','Filled','HandleVisibility', 'off');
hold off
