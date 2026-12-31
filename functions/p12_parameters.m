function prm = p12_parameters(p, simCL)
% P12_PARAMETERS  Parameters of the modified four-tank system for Problems 12-13.
%   Physical parameters, disturbance model, measurement noise, operating
%   point and sampling time are taken from createParameters (p) and
%   createSimSettingsCL (simCL), so that Problems 11-13 use the same values.
%   theta = [a1; a2; a3; a4; gamma1; gamma2] is the parameter vector that is
%   identified by the prediction-error method in Problem 12.3.
    if nargin < 1, p = createParameters(); end
    if nargin < 2, simCL = createSimSettingsCL(p); end

    % Physical parameters (true plant)
    prm.a     = p.a(:);                 % outlet areas [cm^2]
    prm.A     = p.A(:);                 % tank areas [cm^2]
    prm.gamma = p.gamma(:);             % valve splits [-]
    prm.g     = p.g;                    % [cm/s^2]
    prm.rho   = p.rho;                  % [g/cm^3]
    prm.theta = [prm.a; prm.gamma];     % true parameter vector
    prm.thetaNames = {'a_1','a_2','a_3','a_4','\gamma_1','\gamma_2'};
    prm.thetaUnits = {'cm^2','cm^2','cm^2','cm^2','-','-'};

    % Operating point (Problem 11)
    prm.us = [simCL.F1; simCL.F2];      % pump flows [cm^3/s]
    prm.ds = p.FMean(:);                % mean of F3, F4 [cm^3/s]
    prm.xs = p12_steady_state(prm.theta, prm.us, prm.ds, prm);
    prm.hs = prm.xs./(prm.rho*prm.A);

    % Stochastic disturbances, true plant (Ornstein-Uhlenbeck, Problem 2)
    prm.aF   = p.disturbanceRate(:);    % mean-reversion rate [1/s]
    prm.sigF = p.disturbanceSigma(:);   % diffusion [cm^3/s/sqrt(s)]

    % Measurement noise y = [h1; h2] + v
    prm.R = p.measurementCovariance;    % [cm^2]

    % Sampling and integration
    prm.Ts = simCL.Ts;                  % sampling time [s]
    prm.dt = 0.1;                       % Euler-Maruyama step, true plant [s]
    prm.M  = 10;                        % RK4 steps per sample in CD-EKF and OCP

    % CD-EKF tuning (diffusion of the estimator model)
    prm.sigM = 1.0*ones(4,1);           % mass balances [g/sqrt(s)]
    prm.sigD = prm.sigF;                % integrating disturbance states [cm^3/s/sqrt(s)]
    prm.P0   = blkdiag((prm.rho*prm.A(1)*2)^2*eye(4), 20^2*eye(2));  % 2 cm, 20 cm^3/s
    prm.P0pem = blkdiag((prm.rho*prm.A(1)*1)^2*eye(4), 5^2*eye(2)); % plant starts at steady state
end
