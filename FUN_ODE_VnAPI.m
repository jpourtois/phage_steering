% ODEs for n attenuated bacteria

function [dndt] = FUN_ODE_VnAPI(t,y,params, phiV, phiA)

n = params.n; % Number of steerable bacteria

rV = params.rV; % Growth rate of virulent bacteria (Per hour)
rA = params.rA; % Growth rate of attenuated bacteria (Per hour) - vector
muA = params.muA; % Mutation rate (Per hour)
K = params.K; % Carrying capacity

hP = params.hP; % Half saturation constant phage 

kappaV = params.kappaV; % Immune removal rate of virulent bacteria (per hour)
kappaA = params.kappaA; % Immune removal rate of attenuated bacteria (per hour)
hK = params.hK; % Half saturation constant of immune removal

beta = params.beta; % Burst size

sigma = params.sigma; % Basal rate of neutrophil recruitment
alphaV = params.alphaV; % Immune activation by virulent bacteria
alphaA = params.alphaA; % Immune activation by attenuated bacteria
hI = params.hI; % Half saturation constant of immune activation

deltaV = params.deltaV; % Bacterial death rate, Bv
deltaA = params.deltaA; % Bacterial death rate, Ba
deltaP = params.deltaP; % Decay rate (per hour)
deltaI = params.deltaI; % Immune cell death rate (per hour)

Bv = y(1); % Virulent bacteria         
Ba = y(2:1+n); % n attenuated bacteria
P = y(end-1); % Phage
I = y(end); % Immune cells

B = Bv + sum(Ba);

dBv = rV*(1 - muA)*Bv*(1 - B/K) - phiV*Bv*P/(1 + P/hP) - kappaV*I*Bv/(1 + B/hK) - deltaV*Bv;
dBa = (rV.*muA.*Bv./n + rA.*Ba).*(1 - B/K) - phiA.*Ba.*P/(1 + P/hP) - kappaA.*I.*Ba/(1 + B/hK) - deltaA.*Ba;
dP = beta*P/(1 + P/hP)*(phiV*Bv + sum(phiA.*Ba)) - P/(1 + P/hP)*(phiV*Bv + sum(phiA.*Ba)) - deltaP*P;
dI = sigma*(1 + (alphaV*Bv + sum(alphaA.*Ba))/(hI + B)) - deltaI*I;

dndt = [dBv; dBa; dP; dI];

end