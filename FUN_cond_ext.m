% Bv extinction condition for steering (see supp material)

function [cond_ext, lead_term] = FUN_cond_ext(params)

rA = params.rA;
rV = params.rV;
kappaA = params.kappaA;
kappaV = params.kappaV;
hP = params.hP;
hK = params.hK;
deltaP = params.deltaP;
beta = params.beta;
T = params.T;
K = params.K;
phi_ratio = params.phi_ratio;
%phiV = params.phiV;
sigma = params.sigma;
deltaI = params.deltaI;
alphaV = params.alphaV;
alphaA = params.alphaA;

Iv = sigma./deltaI.*(1 + alphaV);
Ia = sigma./deltaI.*(1 + alphaA);

lambda = rA./rV; 
gamma = kappaA./kappaV; 

cond_ext = hK.*Ia.*kappaV.*(gamma - lambda)./((hP.*K).*(lambda - phi_ratio)) + deltaP./(beta.*(T + (K - T).*phi_ratio));
lead_term = deltaP./(beta.*(T + (K - T).*phi_ratio));
