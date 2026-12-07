lambda = 0.3;

params = FUN_default_params(lambda);

params.gamma = 0.7; % 0.5
params.T = 0; % Extinction threshold for analytical
params.hK = 4*10^5;
params.kappaV = 0.1*10^(-7); % Low immune system
params.kappaA = params.kappaV*params.gamma;
params.alphaA = params.alphaV*params.gamma;

params.maxT = 300000;

y0 = [10 1 0 0]; % V,A,P,I
maxT_control = 500;

[t_control,y_control] = ode45(@(t,y) FUN_ODE_VCPI(t,y,params), [0 maxT_control], y0);

y0 = y_control(end,:);
y0(3) = params.phageDose; 

params.phiV = 8*10^(-12);
phi_ratio = 6*10^(-2);
params.phiA = params.phiV*phi_ratio;

[t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VCPI(t,y,params), 0,params.maxT,y0,params.threshold,params,[]);

%%

figure('Units','inches', 'Position', [5, 5, 7, 5]);
%subplot(2,2,1)
plot(t_phage/24,y_phage,'LineWidth',2)
set(gca,'yscale','log')
xlabel('Time (d)')
ylabel('Densities (g^{-1})')
xlim([0 params.maxT/24])
lg = legend('B_{V}','B_{A}','P','I', 'Location','southeast');