function [min_phiV] = FUN_analytical_sum(params)

[cond_inv, lead_term_inv] = FUN_cond_inv(params);
[cond_ext, lead_term_ext] = FUN_cond_ext(params);

min_phiV = lead_term_inv + lead_term_ext;
