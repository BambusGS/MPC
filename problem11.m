% Chapter 11 closed-loop simulations.
% Run problem4_main.m first; run main_problem5.m as well when MODEL is P5.
% Select RUN_MODE and BACKEND below; multi-run mode sweeps every combination.

root = fileparts(mfilename("fullpath"));
addpath(fullfile(root, "functions"));
addpath(fullfile(root, "Problem6_KF_Demo", "functions"));

RUN_MODE = "single"; % "single", "multi" for Monte Carlo, or "compare" step knowledge.
MODEL = "P5"; % Prediction model selector: "P4" or "P5"
BACKEND = "non-lin"; % Plant backend: "linear" (Ch. 5 model as plant) or "non-lin"
DISPLAY_PLOTS = false; % Figures are saved regardless of visibility.
OUTPUT_ANIMATION = true; % Create an mp4 animation of the four-tank system.
if exist("P11_SETTINGS", "var")
    RUN_MODE = P11_SETTINGS.RUN_MODE;
    MODEL = P11_SETTINGS.MODEL;
    BACKEND = P11_SETTINGS.BACKEND;
    DISPLAY_PLOTS = P11_SETTINGS.DISPLAY_PLOTS;
    OUTPUT_ANIMATION = P11_SETTINGS.OUTPUT_ANIMATION;
end

if ~any(RUN_MODE == ["single", "multi", "compare"])
    error("problem11:runMode", "RUN_MODE must be 'single', 'multi', or 'compare'.");
end
if ~any(BACKEND == ["linear", "non-lin"])
    error("problem11:backend", "Problem 11 supports the 'linear' and 'non-lin' backends.");
end
if ~exist("G_final", "var")
    error("problem11:missingP4Models", "Run problem4_main.m first to create the identified P4 models in the workspace.");
end
if MODEL == "P4" && (~exist("markov", "var") || ~exist("Q_id", "var"))
    error("problem11:missingP4NoiseModel", "Run problem6_noise_tuning.m after problem4_main.m to create Q_id for the P4 model.");
end
if MODEL == "P5" && ~exist("disc", "var")
    error("problem11:missingP5Model", "Run main_problem5.m after problem4_main.m to create the P5 model.");
end

p = createParameters();
sim = createSimSettingsCL(p);
sim.gamma1 = p.gamma(1);
sim.gamma2 = p.gamma(2);

artifacts = struct();
artifacts.G_final = G_final;
if exist("markov", "var") && exist("Q_id", "var")
    artifacts.markov = markov;
    artifacts.Q_id = Q_id;
end
if exist("disc", "var")
    artifacts.disc = disc;
end
models = buildModel(MODEL, p, sim, artifacts);
controllerConfigs = repmat(struct("name", "", "mpc", []), numel(models), numel(sim.controllers));
for modelIndex = 1:numel(models)
    for controllerIndex = 1:numel(sim.controllers)
        controllerName = sim.controllers(controllerIndex);
        controllerConfigs(modelIndex, controllerIndex).name = controllerName;
        if controllerName == "P10"
            controllerConfigs(modelIndex, controllerIndex).mpc = mpc_design_soft(models(modelIndex).A, models(modelIndex).B, models(modelIndex).C, models(modelIndex).G, sim.Np, sim.Q, sim.S, sim.Weta, sim.gamma);
        else
            controllerConfigs(modelIndex, controllerIndex).mpc = mpc_design(models(modelIndex).A, models(modelIndex).B, models(modelIndex).C, models(modelIndex).G, sim.Np, sim.Q, sim.S);
        end
    end
end

if RUN_MODE == "single"
    for modelIndex = 1:numel(models)
        for controllerIndex = 1:numel(sim.controllers)
            controller = controllerConfigs(modelIndex, controllerIndex);
            result = runClosedLoopSimulation(p, sim, models(modelIndex), controller, BACKEND, sim.randomSeed);
            plotMPCrun(result, sim, DISPLAY_PLOTS);
            if controller.name == "P10"
                plotP10SoftConstraints(result, sim, DISPLAY_PLOTS);
            end
            if strcmp(BACKEND, "non-lin")
                plotP11DisturbanceNoise(result, sim, DISPLAY_PLOTS);
            end
            fprintf("%s/%s/%s: IAE [%.3g, %.3g] cm s; max input violation %.3g cm^3/s.\n", char(models(modelIndex).name), char(controller.name), char(BACKEND), result.metrics.iae(1), result.metrics.iae(2), result.metrics.maxInputViolation);
            if controller.name == "P10"
                fprintf("  Soft slack integral [%.3g, %.3g] cm s; peak slack [%.3g, %.3g] cm.\n", result.metrics.slackIntegral(1), result.metrics.slackIntegral(2), result.metrics.maxSlack(1), result.metrics.maxSlack(2));
            end
            if OUTPUT_ANIMATION
                fprintf("Creating animation for %s/%s/%s (may take minutes)\n", char(models(modelIndex).name), char(controller.name), char(BACKEND));
                animateFourTankToMp4(result, sim);
            end
        end
    end
elseif RUN_MODE == "compare"
    knownSim = sim;
    knownSim.announceKnownStep = true;
    knownSim.announceUnknownStep = true;
    unknownSim = sim;
    unknownSim.announceKnownStep = false;
    unknownSim.announceUnknownStep = false;

    for modelIndex = 1:numel(models)
        p9KnownResult = [];
        p9UnknownResult = [];
        p10KnownResult = [];
        p10UnknownResult = [];
        for controllerIndex = 1:numel(sim.controllers)
            controller = controllerConfigs(modelIndex, controllerIndex);
            knownResult = runClosedLoopSimulation(p, knownSim, models(modelIndex), controller, BACKEND, sim.randomSeed);
            unknownResult = runClosedLoopSimulation(p, unknownSim, models(modelIndex), controller, BACKEND, sim.randomSeed);
            plotProblem11Knowns(knownResult, unknownResult, sim, DISPLAY_PLOTS);
            if controller.name == "P10"
                plotP10SoftConstraints(knownResult, sim, DISPLAY_PLOTS, unknownResult);
            end
            fprintf("%s/%s/%s: IAE with both steps known [%.3g, %.3g] cm s; both unknown [%.3g, %.3g] cm s.\n", char(models(modelIndex).name), char(controller.name), char(BACKEND), knownResult.metrics.iae(1), knownResult.metrics.iae(2), unknownResult.metrics.iae(1), unknownResult.metrics.iae(2));
            if controller.name == "P10"
                fprintf("  Total soft slack [%.3g, %.3g] cm s (known/unknown); peak [%.3g, %.3g] cm.\n", knownResult.metrics.totalSlackIntegral, unknownResult.metrics.totalSlackIntegral, knownResult.metrics.peakSlack, unknownResult.metrics.peakSlack);
            end
            if controller.name == "P9"
                p9KnownResult = knownResult;
                p9UnknownResult = unknownResult;
            elseif controller.name == "P10"
                p10KnownResult = knownResult;
                p10UnknownResult = unknownResult;
            end
        end
        if ~isempty(p9KnownResult) && ~isempty(p10KnownResult)
            plotProblem11P9P10BandViolations(p9KnownResult, p10KnownResult, sim, DISPLAY_PLOTS, "steps_known");
            plotProblem11P9P10BandViolations(p9UnknownResult, p10UnknownResult, sim, DISPLAY_PLOTS, "steps_unknown");
        end
    end
else
    runProblem11MonteCarlo(p, sim, models, controllerConfigs, DISPLAY_PLOTS);
end



