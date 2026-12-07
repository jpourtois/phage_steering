function [results] = FUN_simulate_phi_parallel(params, phiV_range, phi_ratio_range) 

    y0 = [10^4 1 0 params.sigma/params.deltaI]; % Initial conditions for pre-phage simulation
    maxT = 200;

    phiV = 10^(-7);
    phiA = 10^(-7);
    
    [t_control,y_control] = ode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), [0 maxT], y0);
    
     % Setup initial condition for phage treatment
    y0 = y_control(end,:);
    y0(3) = 10^6;
    maxT = params.maxT;
    
    % Try different adsorption rate and different ratios
    
    results = zeros([length(phiV_range) length(phi_ratio_range) (length(y0)+ 1)]);
    phiV_range_length = length(phiV_range);
    phi_ratio_range_length = length(phi_ratio_range);

    parfor i = 1:phiV_range_length
    
        phiV = phiV_range(i);
    
        for j = 1:phi_ratio_range_length
            
            phi_ratio = phi_ratio_range(j);
        
            phiA = phiV*phi_ratio;

            if params.threshold > 0
                [t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA),0,maxT,y0,params.threshold,params,phiV,phiA,[]);        
            else 
                [t_phage,y_phage] = ode45(@(t,y) FUN_ODE_VAPI(t,y,params,phiV,phiA), [0 maxT], y0);
            end

            length_avg = length(t_phage(t_phage > (maxT - 100)));
            B = mean(y_phage((end-length_avg):end,1:4));

            results_BV(i,j) = B(1);
            results_BA(i,j) = B(2);
            results_P(i,j) = B(3);
            results_I(i,j) = B(4);
    
        end
    
    end
    
    threshold = 1000;
    
    results_all = zeros([length(phiV_range) length(phi_ratio_range)]);

    results_all(results_BA < threshold & results_BV > threshold) = 1; % Failure
    results_all(results_BA > threshold & results_BV < threshold) = 2; % Steering
    results_all(results_BA < threshold & results_BV < threshold) = 3; % Elimination
    results_all(results_BA > threshold & results_BV > threshold) = 4; % Coexistence

    results = cat(3,results_BV,results_BA,results_P, results_I, results_all);

end