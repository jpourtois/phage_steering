% Analytical theory: Minimum adsorption rate for steering

function [min_phiV, indx] = FUN_analytical_max(params)

[cond_inv, lead_term_inv] = FUN_cond_inv(params); % B_a invasion condition, min phi_V
[cond_ext, lead_term_ext] = FUN_cond_ext(params); % B_v extinction condition, min phi_V
cond_mat = [cond_inv; cond_ext];
[min_phiV,indx] = max(cond_mat,[],1); % Maximum of invasion and extinction condition