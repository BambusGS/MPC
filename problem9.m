%% Problem 9: Input-Constrained MPC
% Run problem4_main.m and then main_problem5.m first; they create G_final and disc in the workspace. This keeps model identification outside this script

root = fileparts(mfilename("fullpath"));
addpath(fullfile(root, "functions"));

DISPLAY_FIGURES = false; % Set to true to display figures; figures are always saved
figureVisibility = "off"; % Later plotting internal use
if DISPLAY_FIGURES
    figureVisibility = "on";
end
figureDirectory = fullfile(root, "figures");

% if ~exist("G_final", "var") || ~exist("disc", "var")
%     error("problem9:missingModels", "Run problem4_main.m and main_problem5.m before problem9.m.");
% end

% Convert the identified transfer functions to the same discrete state-space form used by the MPC functions. The chapter's prediction model has no D term
p = createParameters();
sim = createSimSettings(p);
models = struct("name", {}, "A", {}, "B", {}, "C", {}, "G", {});
stepPercent = [10, 25, 50];
if numel(G_final) ~= numel(stepPercent)
    error("problem9:identifiedModelCount", "Expected the three identified Problem 4 models.");
end

for i = 1:numel(G_final)
    [A, B, C, D] = ssdata(c2d(ss(G_final{i}), sim.Ts, "zoh"));
    if norm(D, "fro") > 1e-9
        error("problem9:directFeedthrough", "The MPC prediction model assumes zero direct feedthrough.");
    end
    models(end + 1) = struct("name", sprintf("Problem 4, %.0f%% step model", stepPercent(i)), "A", A, "B", B, "C", C, "G", zeros(size(A, 1), 1));
end

% % Include the discrete deterministic model from Problem 5 once it is fixed
% if abs(disc.Ts - sim.Ts) > 1e-9
%     error("problem9:samplingTime", "The Problem 5 model sampling time must match sim.Ts.");
% end
% models(end + 1) = struct("name", "Problem 5, deterministic linearized model", "A", disc.det.A, "B", disc.det.B, "C", disc.det.C, "G", disc.det.E);


%% Sim parameters setup
predictionTimeMinutes = 10;
requestedSteps = predictionTimeMinutes * 60 / sim.Ts;
predictionHorizon = round(requestedSteps);
actualPredictionTimeMinutes = predictionHorizon * sim.Ts / 60;

if predictionHorizon < 1
    error("problem9:predictionHorizon", "Prediction time must correspond to at least one sample.");
end
fprintf("Prediction horizon: %.2f min requested; %d steps = %.2f min actual (Ts = %.1f s).\n", predictionTimeMinutes, predictionHorizon, actualPredictionTimeMinutes, sim.Ts);


% Use deviation variables and a small output step as a simple closed-loop demonstration. Replace xhat and what with Kalman-filter estimates in use
simulationSteps = numel(sim.t) - 1;
stepTime = 15 * 60; % seconds
results = struct("name", {}, "time", {}, "output", {}, "input", {});

for i = 1:numel(models)
    model = models(i);
    n = size(model.A, 1);
    m = size(model.B, 2);
    pOut = size(model.C, 1);
    q = size(model.G, 2);

    Q = eye(pOut);
    S = 1e-6 * eye(m); % seems to matter
    % 1:1 with Q produces sluggish output response; 1e-3:1 with Q seems to work well as response is sharp and state deviation least; 1e-6:1 hits sharp edges and input limits, shows well difference
    ctrl = mpc_design(model.A, model.B, model.C, model.G, predictionHorizon, Q, S);

    % The example assumes the full state is available and the disturbance estimate is zero; the compute function also accepts filtered estimates
    xhat = zeros(n, 1);
    what = zeros(q, 1);
    uPrev = zeros(m, 1);

    nominalFlow = [sim.F1; sim.F2];
    deltaFlowMax = 50 * ones(predictionHorizon * m, 1);
    constraints.l = repmat(-nominalFlow, predictionHorizon, 1);
    constraints.u = repmat(600 - nominalFlow, predictionHorizon, 1);
    constraints.A = ctrl.Lambda;

    % Stack references for the next N predicted output samples
    referenceTrajectory = zeros(pOut, numel(sim.t));
    referenceTrajectory(1, sim.t >= stepTime) = 10; % Tank 1: +10 cm

    y = zeros(pOut, simulationSteps + 1);
    u = zeros(m, simulationSteps);
    y(:, 1) = model.C * xhat;

    for k = 1:simulationSteps
        % Make step step reference trajectory for the next N predicted output samples
        refIndices = min(k + (1:predictionHorizon), numel(sim.t));
        R = reshape(referenceTrajectory(:, refIndices), [], 1);

        constraints.bl = -deltaFlowMax + ctrl.I0 * uPrev;
        constraints.bu = deltaFlowMax + ctrl.I0 * uPrev;
        [Ustar, uApply, info] = mpc_compute_qp(ctrl, xhat, what, R, uPrev, constraints);
        if info.exitflag <= 0
            fprintf(2, "QP solver failed with exit flag %d.\n", info.exitflag);
            error("problem9:solverFailure", "Stopping because the QP solver failed.");
        end
        [Xpred, Ypred] = mpc_predict(model.A, model.B, model.C, model.G, xhat, what, Ustar);

        deltaU = ctrl.Lambda * Ustar - ctrl.I0 * uPrev;
        constraintTolerance = 1e-6;
        if any(Ustar < constraints.l - constraintTolerance) || any(Ustar > constraints.u + constraintTolerance) || ...
                any(deltaU < -deltaFlowMax - constraintTolerance) || any(deltaU > deltaFlowMax + constraintTolerance)
            error("problem9:constraintViolation", "The QP solution violates an input or input-rate constraint.");
        end
        if norm(Ypred(:) - (info.b + ctrl.Gamma * Ustar), inf) > 1e-9
            error("problem9:predictionMismatch", "Recursive and batch output predictions do not match.");
        end

        xhat = Xpred(:, 1);
        y(:, k + 1) = Ypred(:, 1);
        u(:, k) = uApply;
        uPrev = uApply;
    end

    % Compute the overshoot and peak deviation of the outputs after the step change
    postStep = sim.t >= stepTime;
    y1Overshoot = max(0, max(y(1, postStep) - referenceTrajectory(1, postStep)));
    y2PeakDeviation = max(abs(y(2, :) - referenceTrajectory(2, :)));
    fprintf("%s: y1 overshoot post step = %.3g cm; y2 peak deviation overall = %.3g cm\n", model.name, y1Overshoot, y2PeakDeviation);


    % Compare predicted outputs with their references and show held inputs
    name = sprintf("P9 MPC demo on %s", model.name);
    fig = figure("Name", name, "Visible", figureVisibility);
    tiledlayout(pOut + m, 1);
    sgtitle(name);

    appliedFlow = u + repmat(nominalFlow, 1, size(u, 2));

    for j = 1:pOut
        nexttile;
        plot(sim.t / 60, y(j,:).', "LineWidth", 1.5);
        hold on;
        plot(sim.t / 60, referenceTrajectory(j,:).', "--", "LineWidth", 1.2);
        ylabel(sprintf("y%d [cm]", j));
        legend("Output", "Reference", "Location", "best");
        grid on;
    end

    % Extend the last input sample to the final time for the stairs plot
    inputPlot = [appliedFlow, appliedFlow(:, end)];
    for j = 1:m
        nexttile;
        stairs(sim.t / 60, inputPlot(j,:).', "LineWidth", 1.5);
        ylabel(sprintf("F%d [cm^3/s]", j));
        grid on;
    end
    xlabel("Time [min]");

    savePath = fullfile(figureDirectory, sprintf("problem9_step_%d.png", stepPercent(i)));
    exportgraphics(fig, savePath, "Resolution", 400);
end