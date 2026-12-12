function sim = createSimSettingsCL(p)
    % Simulation and controller settings

    sim.t0 = 0; % start time [s]
    sim.tf = 30 * 60; % end time [s]
    sim.Ts = 10; % sampling time [s]
    sim.t = (sim.t0:sim.Ts:sim.tf).';
    sim.N = numel(sim.t);

    sim.F1 = 300; % nominal pump 1 flow [cm^3/s]
    sim.F2 = 300; % nominal pump 2 flow [cm^3/s]
    sim.initialDisturbance = p.FMean; % initial disturbance flows [cm^3/s]
    sim.reference = [30; 60]; % reference heights for tanks 1 and 2 [cm]
    
    sim.knownStepTime = 20 * 60; % known reference step time [s]
    sim.knownStepOutput = 2; % tank changed by the known step
    sim.knownStepFraction = -0.30; % relative change in the known step reference
    sim.announceKnownStep = true; % expose the known step to the controller ahead of time

    sim.unknownStepTime = 10 * 60; % unannounced reference step time [s]
    sim.unknownStepOutput = 1; % tank changed by the unannounced step
    sim.unknownStepFraction = 0.35; % relative change in the unannounced reference
    sim.announceUnknownStep = false; % expose the unannounced step only after it occurs

    sim.Np = round(4 * 60 / sim.Ts); % prediction horizon [samples], converted from N minutes to samples
    % from observing output 4 minutes is good lookahead, it also cuts down on computation time for the MPC controller
    sim.Q = eye(2); % output weight
    sim.S = 5e-5 * eye(2); % input weight, good around 1e-4 here
    sim.gamma = 2; % Soft output dead-zone half-width, about the qualitatively observed measurement noise of 4cm p-p [cm]
    sim.Weta = 1e1 * eye(2); % Quadratic penalty on soft-constraint slack

    sim.inputMin = 50 * ones(2, 1); % minimum pump flows [cm^3/s]
    sim.inputMax = 500 * ones(2, 1); % maximum pump flows [cm^3/s]
    sim.physicalInputMin = zeros(2, 1);
    sim.physicalInputMax = 600 * ones(2, 1);
    sim.controllerInputLimits.P8 = struct("min", sim.physicalInputMin, "max", sim.physicalInputMax);
    sim.controllerInputLimits.P9 = struct("min", sim.inputMin, "max", sim.inputMax);
    sim.controllerInputLimits.P10 = struct("min", sim.inputMin, "max", sim.inputMax);
    sim.maxInputChange = 25 * ones(2, 1); % maximum flow change per sample [cm^3/s]
    % value here is chosen to showcase the controller's ability to handle input constraints

    sim.initialHeightStdFraction = 0.10; % initial height variation as a fraction of operating height
    sim.initialDisturbanceStd = 2*p.disturbanceSigma; % initial disturbance standard deviation [cm^3/s]
    sim.randomSeed = 68; % seed for repeatable simulations
    sim.monteCarloRuns = 400; % number of scenarios per Monte Carlo comparison

    sim.backends = "non-lin"; % plant backend to use until the linear P5 backend is enabled
        % Add "lin" here when the P5 model creation is enabled
    sim.controllers = ["P8", "P9", "P10"]; % controllers to compare
    sim.p4ModelIndex = 2; % identified P4 model used as the representative model

    sim.figureDirectory = fullfile(fileparts(fileparts(mfilename("fullpath"))), "figures"); % output folder for figures and results
end
