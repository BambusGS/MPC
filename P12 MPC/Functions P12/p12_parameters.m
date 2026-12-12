function prm = p12_parameters()
% P12_PARAMETERS  Parameters of the modified four-tank system for Problem 12.
%   True plant and operating point as in Problems 2, 5, 6 and 11
%   (createParameters / createSimSettingsCL of the group code).
%   p = [a1; a2; a3; a4; gamma1; gamma2] is the parameter vector that is
%   identified by the prediction-error method in 12.3.

    % Physical parameters (true plant)
    prm.a     = 1.2272*ones(4,1);       % outlet areas [cm^2]
    prm.A     = 380.1327*ones(4,1);     % tank areas [cm^2]
    prm.gamma = [0.60; 0.70];           % valve splits [-]
    prm.g     = 981;                    % [cm/s^2]
    prm.rho   = 1.0;                    % [g/cm^3]
    prm.theta = [prm.a; prm.gamma];     % true parameter vector p
    prm.thetaNames = {'a_1','a_2','a_3','a_4','\gamma_1','\gamma_2'};
    prm.thetaUnits = {'cm^2','cm^2','cm^2','cm^2','-','-'};

    % Operating point
    prm.us = [300; 300];                % pump flows [cm^3/s]
    prm.ds = [50; 100];                 % mean of F3, F4 [cm^3/s]
    prm.xs = p12_steady_state(prm.theta, prm.us, prm.ds, prm);
    prm.hs = prm.xs./(prm.rho*prm.A);

    % Stochastic disturbances, true plant (Ornstein-Uhlenbeck, Problem 2)
    prm.aF   = [0.05; 0.05];            % mean-reversion rate [1/s]
    prm.sigF = [5; 5];                  % diffusion [cm^3/s/sqrt(s)]

    % Measurement noise y = [h1; h2] + v
    prm.R = eye(2);                     % [cm^2]

    % Sampling and integration
    prm.Ts = 10;                        % sampling time [s]
    prm.dt = 0.1;                       % Euler-Maruyama step, true plant [s]
    prm.M  = 10;                        % RK4 steps per sample in CD-EKF and OCP

    % CD-EKF tuning (diffusion of the estimator model)
    prm.sigM = 1.0*ones(4,1);           % mass balances [g/sqrt(s)]
    prm.sigD = [5; 5];                  % disturbance states [cm^3/s/sqrt(s)]
    prm.P0   = blkdiag((prm.rho*prm.A(1)*2)^2*eye(4), 20^2*eye(2));  % 2 cm, 20 cm^3/s
    prm.P0pem = blkdiag((prm.rho*prm.A(1)*1)^2*eye(4), 5^2*eye(2)); % plant starts at steady state
end
