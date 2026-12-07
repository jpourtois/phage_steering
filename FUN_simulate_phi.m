% Run simulation across range of adsorption rate and adsorption rate ratio

function [results] = FUN_simulate_phi(params, phiV_range, phi_ratio_range) 

    y0 = [10^4 1 0 params.sigma/params.deltaI]; % Initial conditions for pre-phage simulation
    maxT = 200;

    phiV = 10^(-7);
    phiA = 10^(-7);
    
    [t_control,y_control] = ode45(@(t,y) FUN_ODE_VAPI(t,y,params, phiV, phiA), [0 maxT], y0);
    
    % Setup initial condition for phage treatment
    y0 = y_control(end,:);
    y0(3) = 10^6;
    maxT = params.maxT;
    
    % Run for different adsorption rate and different ratios
    
    results = zeros([length(phiV_range) length(phi_ratio_range) (length(y0)+ 1)]);
    
    for i = 1:length(phiV_range)
    
        phiV = phiV_range(i);
    
        for j = 1:length(phi_ratio_range)
            
            phi_ratio = phi_ratio_range(j);
        
            phiA = phiV*phi_ratio;

            if params.threshold > 0
                [t_phage,y_phage] = myode45(@(t,y) FUN_ODE_VAPI(t,y,params, phiV, phiA),0,maxT,y0,params.threshold,params, phiV, phiA,[]);        
            else 
                [t_phage,y_phage] = ode45(@(t,y) FUN_ODE_VAPI(t,y,params, phiV, phiA), [0 maxT], y0);
            end

            length_avg = length(t_phage(t_phage > (maxT - 100)));
            B = mean(y_phage((end-length_avg):end,1:4));

            results(i,j,1) = B(1); % Virulent bacteria
            results(i,j,2) = B(2); % Attenuated bacteria
            results(i,j,3) = B(3); % Phage 
            results(i,j,4) = B(4); % Neutrophils
    
        end
    
    end
    
    threshold = 1000; % Treatment threshold
    
    results_all = zeros([length(phiV_range) length(phi_ratio_range)]);

    results_BA = squeeze(results(:,:,2));
    results_BV = squeeze(results(:,:,1));
    results_all(results_BA < threshold & results_BV > threshold) = 1; % Failure
    results_all(results_BA > threshold & results_BV < threshold) = 2; % Steering
    results_all(results_BA < threshold & results_BV < threshold) = 3; % Elimination
    results_all(results_BA > threshold & results_BV > threshold) = 4; % Coexistence (failure)

    results(:,:,5) = results_all;

end