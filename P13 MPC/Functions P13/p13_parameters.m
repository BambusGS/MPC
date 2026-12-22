function eco = p13_parameters()
% P13_PARAMETERS  Economic MPC settings for Problem 13.
%   The unit pumping cost c(t) [cost units per litre] is a known forecast,
%   piecewise constant in blocks of tBlock seconds (synthetic, periodic profile).

    % Unit pumping cost
    eco.tBlock = 10*60;                           % [s]
    eco.cBlocks = [1.0 3.0 1.5 4.0 1.0 2.5];      % [cost/L]

    % Minimum levels of the lower tanks and back-off used in the OCP
    eco.zmin    = [20; 30];                       % [cm]
    eco.backoff = [1; 1];                         % [cm]

    % Input bounds (as Problems 11 and 12)
    eco.umin = [50; 50];  eco.umax = [500; 500];  % [cm^3/s]

    % OCP horizon and weights
    eco.N    = 30;                                % 5 min
    eco.rhoL = [10; 10];                          % linear slack penalty  [cost/(cm sample)]
    eco.rhoQ = 10;                                % quadratic slack penalty [cost/(cm^2 sample)]
    eco.S    = 1e-5*eye(2);                       % input-rate regularization
end
