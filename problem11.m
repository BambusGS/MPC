% Chapter 11 closed-loop simulations.
% Run problem4_main.m first so G_final contains the identified P4 models.
% Select RUN_MODE and BACKEND below; multi-run mode sweeps every combination.

root = fileparts(mfilename("fullpath"));
addpath(fullfile(root, "functions"));
addpath(fullfile(root, "Problem6_KF_Demo", "functions"));

RUN_MODE = "single"; % "single" runs P8/P9; "multi" runs Monte Carlo.
MODEL = "P4"; % Prediction model selector: "P4"
BACKEND = "non-lin"; % Plant backend: "non-lin"
DISPLAY_PLOTS = false; % Figures are saved regardless of visibility.
OUTPUT_ANIMATION = true; % Create an mp4 animation of the four-tank system.
    % Add "P5" to MODEL when its model creation is enabled

if ~any(RUN_MODE == ["single", "multi"])
    error("problem11:runMode", "RUN_MODE must be 'single' or 'multi'.");
end
if RUN_MODE == "single" && BACKEND ~= "non-lin"
    error("problem11:backend", "Only the nonlinear backend is enabled until P5 model creation is enabled.");
end
if ~exist("G_final", "var")
    error("problem11:missingP4Models", "Run problem4_main.m first to create the identified P4 models in the workspace.");
end

p = createParameters();
sim = createSimSettingsCL(p);
sim.gamma1 = p.gamma(1);
sim.gamma2 = p.gamma(2);

models = buildProblem11Models(p, sim, G_final, MODEL);
controllerConfigs = repmat(struct("name", "", "mpc", []), numel(models), numel(sim.controllers));
for modelIndex = 1:numel(models)
    for controllerIndex = 1:numel(sim.controllers)
        controllerConfigs(modelIndex, controllerIndex).name = sim.controllers(controllerIndex);
        controllerConfigs(modelIndex, controllerIndex).mpc = mpc_design(models(modelIndex).A, models(modelIndex).B, models(modelIndex).C, models(modelIndex).G, sim.Np, sim.Q, sim.S);
    end
end

if RUN_MODE == "single"
    for modelIndex = 1:numel(models)
        for controllerIndex = 1:numel(sim.controllers)
            controller = controllerConfigs(modelIndex, controllerIndex);
            result = runClosedLoopSimulation(p, sim, models(modelIndex), controller, BACKEND, sim.randomSeed);
            plotProblem11Run(result, sim, DISPLAY_PLOTS);
            fprintf("%s/%s/%s: IAE [%.3g, %.3g] cm s; max input violation %.3g cm^3/s.\n", char(models(modelIndex).name), char(controller.name), char(BACKEND), result.metrics.iae(1), result.metrics.iae(2), result.metrics.maxInputViolation);
            if OUTPUT_ANIMATION
                fprintf("Creating animation for %s/%s/%s... (may take minutes)\n", char(models(modelIndex).name), char(controller.name), char(BACKEND));
                animateFourTankToMp4(result, sim);
            end
        end
    end
else
    runProblem11MonteCarlo(p, sim, models, controllerConfigs, DISPLAY_PLOTS);
end




function models = buildProblem11Models(p, sim, G_final, modelSelector)
    % Build both prediction and estimator models once for this script run.
    if modelSelector ~= "P4"
        error("problem11:unknownModel", "Only the P4 prediction model is enabled.");
    end
    stepPercent = [10, 25, 50];
    if numel(G_final) ~= numel(stepPercent)
        error("problem11:missingP4Models", "Expected the three identified Problem 4 models.");
    end

    op = computeSteadyState([sim.F1; sim.F2], p.FMean, p);
    models = struct("name", {}, "description", {}, "A", {}, "B", {}, "C", {}, "G", {}, "kf", {}, "outputOffset", {}, "operatingPoint", {});

    [A, B, C, D] = ssdata(c2d(ss(G_final{sim.p4ModelIndex}), sim.Ts, "zoh"));
    if norm(D, "fro") > 1e-9
        error("problem11:p4DirectFeedthrough", "The P4 prediction model must have zero direct feedthrough.");
    end

    p4.name = "P4";
    p4.description = sprintf("Problem 4, %.0f%% step model", stepPercent(sim.p4ModelIndex));
    p4.A = A;
    p4.B = B;
    p4.C = C;
    p4.G = zeros(size(A, 1), 1);
    p4.kf.A = A;
    p4.kf.B = B;
    p4.kf.C = C;
    p4.kf.G = eye(size(A, 1));
    p4.kf.Q = 1e-3 * eye(size(A, 1));
    p4.kf.R = p.measurementCovariance;
    p4.kf.P0 = 10 * eye(size(A, 1));
    p4.kf.S = zeros(size(A, 1), size(C, 1));
    p4.outputOffset = op.z;
    p4.operatingPoint = op;
    models(1) = p4;

    % % Include the discrete deterministic linearized model from Problem 5
    % if abs(disc.Ts - sim.Ts) > 1e-9
    %     error("problem11:samplingTime", "The Problem 5 model sampling time must match sim.Ts.");
    % end
    % models(end + 1) = struct("name", "P5", "description", "Problem 5 linearized model", "A", disc.det.A, "B", disc.det.B, "C", disc.det.C, "G", disc.det.E);
end

