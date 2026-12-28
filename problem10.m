%% Problem 10: Input-Constrained MPC with Soft Output Constraints
% Run problem4_main.m, then main_problem5.m, before this script.

root = fileparts(mfilename("fullpath"));
addpath(fullfile(root, "functions"));

DISPLAY_FIGURES = false; % Figures are saved regardless of visibility.

if ~exist("G_final", "var") || isempty(G_final)
    error("problem10:missingP4Models", "Run problem4_main.m before problem10.m.");
end
if ~exist("disc", "var") || isempty(disc)
    error("problem10:missingP5Model", "Run main_problem5.m after problem4_main.m before problem10.m.");
end

if ~exist("markov", "var") || ~exist("Q_id", "var")
    error("problem10:missingP4NoiseModel", "Run problem6_noise_tuning.m after problem4_main.m before problem10.m.");
end
p = createParameters();
sim = createSimSettings(p);
sim.figureDirectory = fullfile(root, "figures");
sim.inputMin = zeros(2, 1);
sim.inputMax = 600 * ones(2, 1);
sim.maxInputChange = 50 * ones(2, 1);
sim.gamma = 2;
sim.Weta = eye(2);
artifacts = struct("G_final", {G_final}, "disc", disc, "markov", markov, "Q_id", Q_id);
modelForms = ["P4", "P5"];
models = buildModel(modelForms(1), p, sim, artifacts);
for i = 2:numel(modelForms)
    models(i) = buildModel(modelForms(i), p, sim, artifacts);
end

predictionTimeMinutes = 10;
predictionHorizon = round(predictionTimeMinutes * 60 / sim.Ts);
if predictionHorizon < 1
    error("problem10:predictionHorizon", "Prediction time must correspond to at least one sample.");
end
fprintf("Prediction horizon: %.2f min requested; %d steps = %.2f min actual (Ts = %.1f s).\n", predictionTimeMinutes, predictionHorizon, predictionHorizon * sim.Ts / 60, sim.Ts);

stepTime = 15 * 60;
referenceTrajectory = zeros(size(models(1).C, 1), numel(sim.t));
referenceTrajectory(1, sim.t >= stepTime) = 10;

for i = 1:numel(models)
    model = models(i);
    controller.name = "P10";
    controller.mpc = mpc_design_soft(model.A, model.B, model.C, model.G, predictionHorizon, eye(size(model.C, 1)), 1e-6 * eye(size(model.B, 2)), sim.Weta, sim.gamma);
    result = runClosedLoopSimulation(p, sim, model, controller, "nominal", sim.randomSeed, referenceTrajectory);

    postStep = sim.t >= stepTime;
    y1Overshoot = max(0, max(result.output(1, postStep) - referenceTrajectory(1, postStep)));
    y2PeakDeviation = max(abs(result.output(2, :) - referenceTrajectory(2, :)));
    fprintf("%s: y1 overshoot post step = %.3g cm; y2 peak deviation overall = %.3g cm; peak planned slack = %.3g cm\n", model.description, y1Overshoot, y2PeakDeviation, max(result.slack(:)));

    plotMPCrun(result, sim, DISPLAY_FIGURES);
    plotP10SoftConstraints(result, sim, DISPLAY_FIGURES);
end
