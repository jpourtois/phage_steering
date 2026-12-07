% B_a invasion condition for steering (see supp. material)

function [cond_inv,lead_term] = FUN_cond_inv(params)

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

lambdaR = rA./rV;
lambdaK = kappaA./kappaV;

cond_inv = 1./(hP.*K.*(lambdaR - phi_ratio)).*(hK.*Iv.*kappaV.*(lambdaK - lambdaR) - phi_ratio.*deltaP.*hP./(beta));
lead_term = hK.*Iv.*kappaV.*(lambdaK - lambdaR)./(hP.*K.*(lambdaR - phi_ratio));


