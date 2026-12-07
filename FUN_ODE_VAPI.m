% ODE for default model 

function [dndt] = FUN_ODE_VAPI(t,y,params, phiV, phiA)

rV = params.rV; % Growth rate of virulent bacteria (Per hour)
rA = params.rA; % Growth rate of attenuated bacteria (Per hour)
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
Ba = y(2); % Attenuated bacteria
P = y(3); % Phages
I = y(4); % Immune cells

B = Bv + Ba;

dBv = rV*(1 - muA)*Bv*(1 - B/K) - phiV*Bv*P/(1 + P/hP) - kappaV*I*Bv/(1 + B/hK) - deltaV*Bv;
dBa = (rV*muA*Bv + rA*Ba)*(1 - B/K) - phiA*Ba*P/(1 + P/hP) - kappaA*I*Ba/(1 + B/hK) - deltaA*Ba;
dP = beta*P/(1 + P/hP)*(phiV*Bv + phiA*Ba) - P/(1 + P/hP)*(phiV*Bv + phiA*Ba) - deltaP*P;
dI = sigma*(1 + (alphaV*Bv + alphaA*Ba)/(hI + B)) - deltaI*I;

dndt = [dBv; dBa; dP; dI];

end