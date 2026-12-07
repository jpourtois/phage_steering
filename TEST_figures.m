%% Quickly visualize results

fntsz = 12;

my_colors = [
    1 0.6 0.4; % Red - Failure
    0.4 0.9 1; % Blue - Steering
    0.4 1 0.6; % Green - Elimination
    1 0.6 0.4; % Red - Failure
    ];

figure;

ax(1) = subplot(2,2,1);
imagesc(log10(phi_ratio_range), log10(phiV_range), squeeze(mat_outcomes(:,:,5)));
colormap(ax(1),my_colors)
xlabel('Adsorption rate ratio \phi_A / \phi_V');
ylabel('B_v Adsorption rate \phi_V (g h^{-1})');
axis xy;
clim([1 4]);
colorbar off; 
text(-0.2, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz);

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
%% Quickly visualize a time series

lambda = 0.3;
gamma = 0.7;
params = FUN_default_params(lambda, gamma);

y0 = [10 1 0 0];
maxT = 500;
threshold = 10^(-3);

[t_control,y_control] = ode45(@(t,y) FUN_ODE_VCPI(t,y,params), [0 maxT], y0);

y0 = y_control(end,:);
y0(3) = params.phageDose;
maxT = 100*24;

phiV = 6.3*10^(-9);
phi_ratio = phi_ratio_range(10);
phiA = phiV*phi_ratio;

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VCPI(t,y,params, phiV, phiA), 0,maxT,y0,threshold,params,[]);

figure;
plot(t_phage/24,y_phage,'LineWidth',2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (per g)')
title('Steering')
ylim([10^(-1) 10^13])
legend('B_{V}','B_{A}','P','I', 'Location','southeast')
text(-0.2, 1.05, '(D)', 'Units', 'normalized','FontSize',fntsz);
hold on;
plot(maxT*0.05/24, 1, 'ok','HandleVisibility', 'off');
hold off

