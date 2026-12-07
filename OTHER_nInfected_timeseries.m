lambda = 0.3;
gamma = 0.7;

params = FUN_default_params(lambda, gamma);

params.T = 10^3; % Outcome threshold for analytical

%% Time series analysis

phiV = 1*10^(-7);
phi_ratio = 0.01;
phiA = phiV*phi_ratio;

% Run pre-phage simulation

y0 = [10 1 zeros(1, params.n) zeros(1, params.n) 0 0]; % V,A,Ev,Ea, P,I
maxT_control = 500;

[t_control,y_control] = ode45(@(t,y) FUN_ODE_VAnEPI(t,y,params, phiV, phiA), [0 maxT_control], y0);

y0 = y_control(end,:);
y0(end - 1) = params.phageDose; 

figure;
plot(t_control/24,y_control(:,[1 2 end]),'LineWidth',2)
colororder(colors_n1);
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (per g)')

%% Show elimination

maxT = 30*24;
phiV = 1*10^(-7);
phi_ratio = 0.01;
phiA = phiV*phi_ratio;

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VAnEPI(t,y,params, phiV, phiA), 0,maxT,y0,params.threshold,params, phiV, phiA,[]);
%[t_phage,y_phage] = ode45(@(t,y) FUN_ODE_VCPI(t,y,params), [0 maxT], y0);

figure;
subplot(2,2,1)
plot(t_phage/24,y_phage(:,[1 2 end-1 end]),'LineWidth',2) %
colororder(colors_n1);
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (per g)')
subtitle('Elimination','FontSize',fntsz)
%ylim([10^(-3) 10^16])
xlim([0 maxT/24])
yticks([10^0 10^5 10^10 10^15])
lg = legend('B_{V}{   }','B_{A}','P','I', 'Location','southeast', 'FontSize', 12);
lg.ItemTokenSize(1) = 20;
legend boxoff
text(-0.1, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz);
%text(0.95, 0.95, '\phi_V = 10^{-7} g h^{-1}', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
%text(0.95, 0.9, '\phi_A = 0.01 \phi_V', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
hold on;
plot(maxT*0.05/24, 10^(15),'ok', 'MarkerFaceColor','black','HandleVisibility', 'off');
hold off
%%

% Show steering

maxT = 60*24;
params.phiV = 6*10^(-9);
phi_ratio = 0.01;
params.phiA = params.phiV*phi_ratio;

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VAnEPI(t,y,params), 0,maxT,y0,params.threshold,params,[]);
%[t_phage,y_phage] = ode45(@(t,y) FUN_ODE_VCPI(t,y,params), [0 maxT], y0);

subplot(2,2,2)
plot(t_phage/24,y_phage(:,[1 2 end-1 end]),'LineWidth',2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (per g)')
subtitle('Steering','FontSize',fntsz)
ylim([10^(-3) 10^16])
xlim([0 maxT/24])
yticks([10^0 10^5 10^10 10^15])
lg = legend('B_{V}{   }','B_{A}','P','I', 'Location','southeast', 'FontSize', 12);
lg.ItemTokenSize(1) = 20;
legend boxoff
text(-0.1, 1.05, '(B)', 'Units', 'normalized','FontSize',fntsz);
%text(0.95, 0.95, '\phi_V = 6 \times 10^{-9} g h^{-1}', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
%text(0.95, 0.9, '\phi_A = 0.01 \phi_V', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
hold on;
plot(maxT*0.05/24, 10^(15), 'sk', 'MarkerFaceColor','black','HandleVisibility', 'off');
hold off

% Show suppression of mutant

maxT = 30*24;
params.phiV = 2*10^(-9);
phi_ratio = 0.6;
params.phiA = params.phiV*phi_ratio;

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VAnEPI(t,y,params), 0,maxT,y0, params.threshold,params,[]);
%[t_phage,y_phage] = ode45(@(t,y) FUN_ODE_VCPI(t,y,params), [0 maxT], y0);

subplot(2,2,3)
plot(t_phage/24,y_phage(:,[1 2 end-1 end]),'LineWidth',2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (per g)')
subtitle('Treatment failure - No competitive release','FontSize',fntsz)
ylim([10^(-3) 10^16])
xlim([0 maxT/24])
yticks([10^0 10^5 10^10 10^15])
lg = legend('B_{V}{   }','B_{A}','P','I', 'Location','southeast', 'FontSize', 12);
lg.ItemTokenSize(1) = 20;
legend boxoff
text(-0.1, 1.05, '(C)', 'Units', 'normalized','FontSize',fntsz);
%text(0.95, 0.95, '\phi_V = 2 \times 10^{-9} g h^{-1}', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
%text(0.95, 0.9, '\phi_A = 0.6 \phi_V', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
hold on;
plot(maxT*0.05/24, 10^(15), '^k', 'MarkerFaceColor','black','HandleVisibility', 'off');
hold off

% Show long-term coexistence
maxT = 300*24;
params.phiV = 2*10^(-9);
phi_ratio = 0.00001;
params.phiA = params.phiV*phi_ratio;

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VAnEPI(t,y,params), 0,maxT,y0,params.threshold,params,[]);
%[t_phage,y_phage] = ode45(@(t,y) FUN_ODE_VCPI(t,y,params), [0 maxT], y0);

subplot(2,2,4)
plot(t_phage/24,y_phage(:,[1 2 end-1 end]),'LineWidth',2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (per g)')
subtitle('Treatment failure - Coexistence of B_V and B_A','FontSize',fntsz)
ylim([10^(-3) 10^16])
yticks([10^0 10^5 10^10 10^15])
lg = legend('B_{V}{   }','B_{A}','P','I', 'Location','southeast', 'FontSize', 12);
lg.ItemTokenSize(1) = 20;
legend boxoff
text(-0.1, 1.05, '(D)', 'Units', 'normalized','FontSize',fntsz);
%text(0.95, 0.95, '\phi_V = 2 \times 10^{-9} g h^{-1}', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
%text(0.95, 0.89, '\phi_A = 10^{-5} \phi_V', 'Units', 'normalized','FontSize',fntsz, 'HorizontalAlignment', 'right');
hold on;
plot(maxT*0.05/24, 10^(15), 'vk', 'MarkerFaceColor','black','HandleVisibility', 'off');
hold off