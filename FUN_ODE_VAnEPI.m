% ODEs for model with n infected (exposed) classes
% y: vector of initial conditions [Bv Ba I1s I2s ... P I]
% Params: List of parameters
% phiV, phiA: Adsorption rates

function [dndt] = FUN_ODE_VAnEPI(t,y, params, phiV, phiA)

rV = params.rV; % Growth rate of virulent bacteria (Per hour)
rA = params.rA; % Growth rate of chornic bacteria (Per hour)
muA = params.muA; % Mutation rate (Per hour)
K = params.K; % Carrying capacity

hP = params.hP; % Half saturation constant phage 

kappaV = params.kappaV; % Immune removal rate of virulent bacteria (per hour)
kappaA = params.kappaA; % Immune removal rate of chronic bacteria (per hour)
hK = params.hK; % Half saturation constant of immune removal

etaV = params.etaV; % Lysis rate of virulent infected cells
etaA = params.etaA; % Lysis rate of attenuated infected cells
beta = params.beta; % Burst size

sigma = params.sigma; % Basal rate of neutrophil recruitment
alphaV = params.alphaV; % Immune activation by virulent bacteria
alphaA = params.alphaA; % Immune activation by chronic bacteria
hI = params.hI; % Half saturation constant of immune activation

deltaV = params.deltaV; % Bacterial death rate, Bv
deltaA = params.deltaA; % Bacterial death rate, Ba
deltaP = params.deltaP; % Decay rate (per hour)
deltaI = params.deltaI; % Immune cell death rate (per hour)

n = params.n; % Number of infected cell class
m = 2; % Number of bacteria (default = 2, virulent and attenuated)

Bv = y(1);                          % Virulent bacteria (1,1)        
Ba = y(2);                          % Attenuated bacteria (1,1)
P = y(end - 1);                     % Phage (1,1)
I = y(end);                         % Immune cells (1,1)

E_vec = y(3:end-2);                 % Vector with infected cells (m*n,1)
E_mat = reshape(E_vec, [m, n])';
%E_mat = reshape(E_vec, [n, m]);    % Matrix with n rows (infected) and m columns (n,m)

E1 = E_mat(1,:);                    % First stage of infected cells (1,m)
En_1 = E_mat(1:(n - 1),:);          % First to n-1 stage of infected cells (n-1, m)
En = E_mat(2:n,:);                  % Second to n stages of infected cells (n-1, m)

B = Bv + Ba;
% Note: Currently infected cells don't interact with immune systems
dBv = rV*(1 - muA)*Bv*(1 - B/K) - phiV*Bv*P/(1 + P/hP) - kappaV*I*Bv/(1 + B/hK) - deltaV*Bv; %(1,1)
dBa = (rV*muA*Bv + rA*Ba)*(1 - B/K) - phiA*Ba*P/(1 + P/hP) - kappaA*I*Ba/(1 + B/hK) - deltaA*Ba; % (1,1)
dE1_Bv = P/(1 + P/hP)*phiV*Bv - n*etaV.*E1(:,1) - deltaV.*E1(:,1); %(1, 1)
dEn_Bv = n*etaV.*(En_1(:,1) - En(:,1)) - deltaV.*En(:,1); %(n-1,m)
dE1_Ba = P/(1 + P/hP)*phiA*Ba - n*etaA*E1(:,2) - deltaA*E1(:,2); %(1, 1)
dEn_Ba = n*etaA.*(En_1(:,2) - En(:,2)) - deltaA.*En(:,2); %(n-1,m)
dP = beta.*n.*(etaV.*En(end,1) + etaA.*En(end,2)) - P/(1 + P/hP).*(phiV*Bv + phiA*Ba) - deltaP*P; %(1,m)
dI = sigma*(1 + (alphaV*Bv + alphaA*Ba)/(hI + B)) - deltaI*I;

dE_mat = [dE1_Bv dE1_Ba; dEn_Bv dEn_Ba];

dE_vec = reshape(dE_mat',[],1);
%dE_vec = reshape(dE_mat,[],1);

dndt = [dBv; dBa; dE_vec; dP; dI];

end
