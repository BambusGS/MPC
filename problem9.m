%% Problem 9: Input-Constrained MPC
% Run problem4_main.m, then main_problem5.m, before this script.

root = fileparts(mfilename("fullpath"));
addpath(fullfile(root, "functions"));

DISPLAY_FIGURES = false; % Set to true to display figures; figures are always saved
figureVisibility = "off";
if DISPLAY_FIGURES
    figureVisibility = "on";
end
figureDirectory = fullfile(root, "figures");

if ~exist("G_final", "var") || isempty(G_final)
    error("problem9:missingP4Models", "Run problem4_main.m before problem9.m.");
end
if ~exist("disc", "var") || isempty(disc)
    error("problem9:missingP5Model", "Run main_problem5.m after problem4_main.m before problem9.m.");
end

p = createParameters();
sim = createSimSettings(p);
sim.inputMin = zeros(2, 1);
sim.inputMax = 600 * ones(2, 1);
sim.maxInputChange = 50 * ones(2, 1);
artifacts = struct();
artifacts.G_final = G_final;
artifacts.disc = disc;
modelForms = ["P4", "P5"];
models = buildModel(modelForms(1), p, sim, artifacts);
for i = 2:numel(modelForms)
    models(i) = buildModel(modelForms(i), p, sim, artifacts);
end

predictionTimeMinutes = 10;
predictionHorizon = round(predictionTimeMinutes * 60 / sim.Ts);
actualPredictionTimeMinutes = predictionHorizon * sim.Ts / 60;
if predictionHorizon < 1
    error("problem9:predictionHorizon", "Prediction time must correspond to at least one sample.");
end
fprintf("Prediction horizon: %.2f min requested; %d steps = %.2f min actual (Ts = %.1f s).\n", predictionTimeMinutes, predictionHorizon, actualPredictionTimeMinutes, sim.Ts);

stepTime = 15 * 60;
referenceTrajectory = zeros(size(models(1).C, 1), numel(sim.t));
referenceTrajectory(1, sim.t >= stepTime) = 10;

for i = 1:numel(models)
    model = models(i);
    nInputs = size(model.B, 2);
    nOutputs = size(model.C, 1);
    Q = eye(nOutputs);
    S = 1e-6 * eye(nInputs);
    controller.name = "P9";
    controller.mpc = mpc_design(model.A, model.B, model.C, model.G, predictionHorizon, Q, S);

    result = runClosedLoopSimulation(p, sim, model, controller, "linear", sim.randomSeed, referenceTrajectory);
    y = result.output;
    u = result.input;

    postStep = sim.t >= stepTime;
    y1Overshoot = max(0, max(y(1, postStep) - referenceTrajectory(1, postStep)));
    y2PeakDeviation = max(abs(y(2, :) - referenceTrajectory(2, :)));
    fprintf("%s: y1 overshoot post step = %.3g cm; y2 peak deviation overall = %.3g cm\n", model.description, y1Overshoot, y2PeakDeviation);

    name = sprintf("P9 MPC demo on %s", model.description);
    fig = figure("Name", name, "Visible", figureVisibility);
    tiledlayout(nOutputs + nInputs, 1);
    sgtitle(name);

    nominalFlow = [sim.F1; sim.F2];
    appliedFlow = u + repmat(nominalFlow, 1, size(u, 2));
    for j = 1:nOutputs
        nexttile;
        plot(sim.t / 60, y(j,:).', "LineWidth", 1.5);
        hold on;
        plot(sim.t / 60, referenceTrajectory(j,:).', "--", "LineWidth", 1.2);
        ylabel(sprintf("y%d [cm]", j));
        legend("Output", "Reference", "Location", "best");
        grid on;
    end

    inputPlot = [appliedFlow, appliedFlow(:, end)];
    for j = 1:nInputs
        nexttile;
        stairs(sim.t / 60, inputPlot(j,:).', "LineWidth", 1.5);
        ylabel(sprintf("F%d [cm^3/s]", j));
        grid on;
    end
    xlabel("Time [min]");

    if strcmp(model.name, "P4")
        savePath = fullfile(figureDirectory, "problem9_step_25.png");
    else
        savePath = fullfile(figureDirectory, "problem9_P5.png");
    end
    exportgraphics(fig, savePath, "Resolution", 400);
end
