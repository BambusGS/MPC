function sim = createSimSettingsCL(p)
    % Simulation and controller settings

    sim.t0 = 0; % start time [s]
    sim.tf = 45 * 60; % end time [s]
    sim.Ts = 10; % sampling time [s]
    sim.t = (sim.t0:sim.Ts:sim.tf).';
    sim.N = numel(sim.t);

    sim.F1 = 300; % nominal pump 1 flow [cm^3/s]
    sim.F2 = 300; % nominal pump 2 flow [cm^3/s]
    sim.initialDisturbance = p.FMean; % initial disturbance flows [cm^3/s]
    sim.reference = [30; 60]; % reference heights for tanks 1 and 2 [cm]
    
    sim.knownStepTime = 30 * 60; % known reference step time [s]
    sim.knownStepOutput = 2; % tank changed by the known step
    sim.knownStepFraction = -0.20; % relative change in the known step reference

    sim.unknownStepTime = 15 * 60; % unannounced reference step time [s]
    sim.unknownStepOutput = 1; % tank changed by the unannounced step
    sim.unknownStepFraction = 0.25; % relative change in the unannounced reference

    sim.Np = round(10 * 60 / sim.Ts); % prediction horizon [samples], converted from N minutes to samples
    sim.Q = eye(2); % output weight
    sim.S = 1e-4 * eye(2); % input weight, good around 1e-4 here

    sim.inputMin = 100 * ones(2, 1); % minimum pump flows [cm^3/s]
    sim.inputMax = 500 * ones(2, 1); % maximum pump flows [cm^3/s]
    sim.physicalInputMin = zeros(2, 1);
    sim.physicalInputMax = 600 * ones(2, 1);
    sim.maxInputChange = 50 * ones(2, 1); % maximum flow change per sample [cm^3/s]

    sim.initialHeightStdFraction = 0.05; % initial height variation as a fraction of operating height
    sim.initialDisturbanceStd = p.disturbanceSigma; % initial disturbance standard deviation [cm^3/s]
    sim.randomSeed = 68; % seed for repeatable simulations
    sim.monteCarloRuns = 50; % number of scenarios per Monte Carlo comparison

    sim.backends = "non-lin"; % plant backend to use until the linear P5 backend is enabled
        % Add "lin" here when the P5 model creation is enabled
    sim.controllers = ["P8", "P9"]; % controllers to compare
        % Add P10 here when its controller is implemented
    sim.p4ModelIndex = 2; % identified P4 model used as the representative model

    sim.figureDirectory = fullfile(fileparts(fileparts(mfilename("fullpath"))), "figures"); % output folder for figures and results
end
