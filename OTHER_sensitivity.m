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

fntsz = 12;

% Model parameters
lambda = 0.3;
gamma = 0.7;

params = FUN_default_params(lambda, gamma);

params.T = 10^(-3); % Analytical outcome threshold

phi_ratio_range_analytical = 10.^(-6:0.001:-0.2); %-0.52
params.phi_ratio = phi_ratio_range_analytical;
params.phi_ratio = params.phi_ratio(params.phi_ratio < lambda);

[min_phiV,indx] = FUN_analytical_max(params);

params_fig = params;

%%
params = params_fig;
ax(3) = subplot(1,3,3);
hold on
set(gca, 'xscale','log')
set(gca, 'yscale','log')
ylim([10^(-12) 10^(-6)])
text(-0.2, 1.05, '(C)', 'Units', 'normalized','FontSize',fntsz);

deltaP_range = 10.^(-3:0.5:-1);

for i = 1:length(deltaP_range)

    params.deltaP = deltaP_range(i);

    [min_phiV,indx] = FUN_analytical_max(params);

    plot(params.phi_ratio,min_phiV,'-','LineWidth',2)

end
colororder(ax(3),colors_grey);
xlabel('Ratio of adsorption rate \phi_A / \phi_V');
ylabel('Adsorption rate ratio B_v \phi_V');
legend('\delta_p =' + compose(" %.1e", deltaP_range), 'Location','southwest')


%%
params = params_fig;
ax(5) = subplot(3,2,5);
text(-0.2, 1.05, '(E)', 'Units', 'normalized','FontSize',fntsz);
ylim([10^(-12) 10^(-6)])
hold on
set(gca, 'xscale','log')
set(gca, 'yscale','log')

rV_range = [0.1,0.3,0.5,1,2];

for i = 1:length(rV_range)

    params.rV = rV_range(i);
    params.deltaV = rV_range(i)*0.007;
    params.rA = params.rV*params.lambdaR;
    params.deltaA = params.deltaV*params.lambdaR;
    %params.kappaA = params.kappaV*0.7*lambda_range(i)/0.3; % Uncomment to
    %keep fitness similar
    %params.alphaA = params.alphaV*0.7*lambda_range(i)/0.3;

    cond_inv = FUN_cond_inv(params);
    cond_ext = FUN_cond_ext(params);
    %params.phi_ratio = phi_ratio_range_analytical;
    %params.phi_ratio = params.phi_ratio(params.phi_ratio <= lambda_range(i));
    [min_phiV,indx] = FUN_steer_analytical(params);
    
    plot(params.phi_ratio,min_phiV,'-','LineWidth',2)

end

colororder(ax(5),colors_grey);
xlabel('Ratio of adsorption rate \phi_A / \phi_V');
ylabel('Adsorption rate ratio B_v \phi_V');

legend('r_V =' + compose(" %.2e", rV_range), 'Location','southwest')


%%
params = params_fig;
ax(2) = subplot(1,3,2);
hold on
set(gca, 'xscale','log')
set(gca, 'yscale','log')
text(-0.2, 1.05, '(C)', 'Units', 'normalized','FontSize',fntsz);

kappaV_range = 10.^(-8:0.5:-6);

for i = 1:length(kappaV_range)

    params.kappaV = kappaV_range(i);
    params.kappaA = params.kappaV*params.lambdaK;
    params.alphaA = params.alphaV*params.lambdaK;

    cond_inv = FUN_cond_inv(params);
    cond_ext = FUN_cond_ext(params);
    [min_phiV,indx] = FUN_steer_analytical(params);

    plot(params.phi_ratio,min_phiV,'-','LineWidth',2)

end
colororder(ax(2),colors_grey);
xlabel('Ratio of adsorption rate \phi_A / \phi_V');
ylabel('Adsorption rate ratio B_v \phi_V');
legend('\kappa_V =' + compose(" %.2e", kappaV_range), 'Location','southwest')


%%
params = params_fig;
figure;
hold on
set(gca, 'xscale','log')
set(gca, 'yscale','log')

T_range = 10.^(-4:1:3);

for i = 1:length(T_range)

    params.T = T_range(i);

    cond_inv = FUN_cond_inv(params);
    cond_ext = FUN_cond_ext(params);
    [min_phiV,indx] = FUN_steer_analytical(params);

    plot(params.phi_ratio,min_phiV,'-','LineWidth',2)

end

legend('Threshold =' + compose(" %.2e", T_range), 'Location','southwest')


