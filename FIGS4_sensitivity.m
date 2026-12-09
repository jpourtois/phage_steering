% Plotting parameters

my_colors = [
    1 0.6 0.4; % Red - Failure
    0.4 0.9 1; % Blue - Steering
    0.4 1 0.6; % Green - Elimination
    1 0.6 0.4; % Red - Failure
    ];

colors_grey = [
    0.1    0.1    0.1;
    0.3    0.3    0.3;
    0.5    0.5    0.5;
    0.75   0.75  0.75;
    0.9    0.9    0.9
    ];

fntsz = 11;

% Model parameters
lambda = 0.3;
gamma = 0.7;

params = FUN_default_params(lambda, gamma);

params.T = 10^(3); % Analytical outcome threshold

phi_ratio_range_analytical = 10.^(-6:0.001:-0.2); %-0.52
params.phi_ratio = phi_ratio_range_analytical;

params_fig = params;

% Panel A
params = params_fig; % Reset params
figure;
ax(1) = subplot(1,2,1);
text(-0.25, 1.05, '(A)', 'Units', 'normalized','FontSize',fntsz);
ylim([10^(-12) 10^(-6)])
hold on
set(gca, 'xscale','log')
set(gca, 'yscale','log')

lambda_range = [0.01,0.1,0.3,0.5];
rA_range = lambda_range.*params.rV;

for i = 1:length(lambda_range)

    params.rA = rA_range(i);
    params.deltaA = params.deltaV*lambda_range(i);
    %params.kappaA = params.kappaV*0.7*lambda_range(i)/0.3; % Uncomment to
    %keep fitness similar
    %params.alphaA = params.alphaV*0.7*lambda_range(i)/0.3;

    params.phi_ratio = phi_ratio_range_analytical;
    params.phi_ratio = params.phi_ratio(params.phi_ratio <= lambda_range(i));
    [min_phiV,indx] = FUN_analytical_max(params);

    phi_limit = (params.rV - params.deltaV)/params.hP;
    params.phi_ratio = params.phi_ratio(min_phiV < phi_limit);
    min_phiV = min_phiV(min_phiV < phi_limit);
    
    plot(params.phi_ratio,min_phiV,'-','LineWidth',2)

end

colororder(ax(1),colors_grey);
xlabel('Adsorption rate ratio \phi_A / \phi_V', 'FontSize',fntsz);
ylabel('Adsorption rate to B_v \phi_V (g h^{-1})','FontSize',fntsz);
legend('\lambda = ' + string(lambda_range), 'Location','southwest','FontSize',fntsz)
legend box off

% Panel B
params = params_fig; % Reset params

ax(2) = subplot(1,2,2);
xlabel('Adsorption rate ratio \phi_A / \phi_V','FontSize',fntsz)
ylabel('Adsorption rate to B_V \phi_V (g h^{-1})','FontSize',fntsz)
text(-0.25, 1.05, '(B)', 'Units', 'normalized','FontSize',fntsz);
ylim([10^(-12) 10^(-6)])
hold on
set(gca, 'xscale','log')
set(gca, 'yscale','log')

gamma_range = 0.40:0.15:0.85;
kappaA_range = gamma_range.*params.kappaV;
alphaA_range = gamma_range.*params.alphaV;

for i = 1:length(gamma_range)

    params.kappaA = kappaA_range(i);
    params.alphaA = alphaA_range(i);

    params.phi_ratio = phi_ratio_range_analytical;
    params.phi_ratio = params.phi_ratio(params.phi_ratio <= lambda);
    [min_phiV,indx] = FUN_analytical_max(params);

    phi_limit = (params.rV - params.deltaV)/params.hP;
    params.phi_ratio = params.phi_ratio(min_phiV < phi_limit);
    min_phiV = min_phiV(min_phiV < phi_limit);

    plot(params.phi_ratio,min_phiV,'-','LineWidth',2)

end
colororder(ax(2),colors_grey);

lgd = legend("\gamma = "+ string(gamma_range), 'Location','southwest','FontSize',fntsz);
legend box off

