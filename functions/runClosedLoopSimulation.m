function result = runClosedLoopSimulation(p, sim, model, controller, backend, seed, referenceTrajectory)
    if nargin < 7
        referenceTrajectory = [];
    end
    backend = lower(string(backend));
    % nominal: the prediction model is the plant, no noise, exact state (Ch. 8-10)
    % linear:  linearized physical model (Ch. 5) as plant, same noise, disturbances,
    %          Kalman filter and loop as the nonlinear backend (Ch. 11)
    % non-lin: nonlinear mass balances integrated with ode45 (Ch. 11)
    if ~isscalar(backend) || ~any(backend == ["nominal", "linear", "non-lin"])
        error("runClosedLoopSimulation:unknownBackend", "backend must be 'nominal', 'linear' or 'non-lin'.");
    end

    nSamples = numel(sim.t);
    if isfield(sim, "N") && sim.N ~= nSamples
        error("runClosedLoopSimulation:sampleCount", "sim.N must match the number of samples in sim.t.");
    end
    nStates = size(model.A, 1);
    nInputs = size(model.B, 2);
    nOutputs = size(model.C, 1);
    nominalInput = [sim.F1; sim.F2];
    if numel(nominalInput) ~= nInputs
        error("runClosedLoopSimulation:inputDimensions", "The nominal input count must match the model.");
    end

    [referenceTrajectory, useScheduledReference] = prepareReference(sim, model, nSamples, referenceTrajectory);
    result.seed = seed;
    result.backend = char(backend);
    result.model = char(model.name);
    result.controller = char(controller.name);
    result.t = sim.t(:);
    result.reference = referenceTrajectory;
    result.nominalInput = nominalInput;
    result.outputOffset = model.outputOffset(:); % steady-state levels, to plot nominal (deviation) runs in absolute levels
    result.slack = zeros(nOutputs, nSamples - 1);
    if isfield(model, "biasStates")
        result.biasStates = model.biasStates;
    else
        result.biasStates = [];
    end

    if backend == "nominal"
        result = runLinear(p, sim, model, controller, referenceTrajectory, useScheduledReference, result);
    else
        result = runNonlinear(p, sim, model, controller, seed, referenceTrajectory, useScheduledReference, result, backend);
    end
end

function result = runLinear(p, sim, model, controller, referenceTrajectory, useScheduledReference, result)
    nSamples = numel(sim.t);
    nStates = size(model.A, 1);
    nInputs = size(model.B, 2);
    nOutputs = size(model.C, 1);
    xhat = zeros(nStates, 1);
    uPrevious = zeros(nInputs, 1);
    output = zeros(nOutputs, nSamples);
    inputDeviation = zeros(nInputs, nSamples - 1);
    stateEstimate = zeros(nStates, nSamples);
    output(:, 1) = model.C * xhat;
    stateEstimate(:, 1) = xhat;

    for k = 1:nSamples - 1
        R = getReferenceHorizon(sim, model, referenceTrajectory, useScheduledReference, k, controller.mpc.N);
        constraints = buildInputConstraints(controller, sim, uPrevious);
        [Ustar, uApply, info] = solveController(controller, xhat, zeros(size(model.G, 2), 1), R, uPrevious, constraints);
        validateSolution(controller, sim, Ustar, uApply, info, xhat, zeros(size(model.G, 2), 1), R, uPrevious, constraints);

        [Xpred, Ypred] = mpc_predict(model.A, model.B, model.C, model.G, xhat, zeros(size(model.G, 2), 1), Ustar);
        xhat = Xpred(:, 1);
        output(:, k + 1) = Ypred(:, 1);
        inputDeviation(:, k) = uApply;
        stateEstimate(:, k + 1) = xhat;
        if string(controller.name) == "P10"
            result.slack(:, k) = info.slack;
        end
        uPrevious = uApply;
    end

    result.output = output;
    result.outputMode = "deviation";
    result.input = inputDeviation;
    result.inputDeviation = inputDeviation;
    result.stateEstimate = stateEstimate;
    result.pumpFlow = inputDeviation + repmat(nominalInputFor(sim, nInputs), 1, nSamples - 1);
end

function result = runNonlinear(p, sim, model, controller, seed, referenceTrajectory, useScheduledReference, result, backend)
    % Shared closed loop for the "linear" and "non-lin" backends. Only the
    % plant step differs, so both backends see identical noise realizations.
    if nargin < 9
        backend = "non-lin";
    end
    linearPlant = backend == "linear";
    if linearPlant && (~isfield(model, "linearPlant") || isempty(model.linearPlant))
        error("runClosedLoopSimulation:missingLinearPlant", "The linear backend needs model.linearPlant (Ch. 5 model). Pass disc to buildModel.");
    end
    nSamples = numel(sim.t);
    nStates = size(model.A, 1);
    nFilterStates = size(model.kf.A, 1);
    nInputs = size(model.B, 2);
    nOutputs = size(model.C, 1);
    nominalInput = [sim.F1; sim.F2];
    op = model.operatingPoint;

    initialStream = RandStream("mt19937ar", "Seed", seed); % was sim.randomSeed: identical initial conditions in every Monte Carlo run
    scenario.initialHeightOffset = sim.initialHeightStdFraction .* op.h .* randn(initialStream, 4, 1);
    scenario.initialDisturbanceOffset = sim.initialDisturbanceStd .* randn(initialStream, 2, 1);

    rng(seed, "twister");
    measurementFactor = chol(p.measurementCovariance, "lower");
    scenario.measurementNoise = measurementFactor * randn(nOutputs, nSamples);
    scenario.disturbanceNoise = randn(2, nSamples - 1);

    trueMass = max(op.x + p.rho .* p.A .* scenario.initialHeightOffset, 0);
    linearMassDeviation = trueMass - op.x; % state of the linear plant (mass deviations)
    disturbance = sim.initialDisturbance + scenario.initialDisturbanceOffset;
    xPredicted = zeros(nFilterStates, 1);
    PPredicted = model.kf.P0;
    uPrevious = zeros(nInputs, 1);

    result.trueHeights = zeros(nSamples, 4);
    result.measuredOutput = zeros(nSamples, nOutputs);
    result.filteredOutput = zeros(nSamples, nOutputs);
    result.predictedOutput = zeros(nSamples, nOutputs);
    result.stateEstimate = zeros(nFilterStates, nSamples);
    result.pumpFlow = zeros(nInputs, nSamples - 1);
    result.inputDeviation = zeros(nInputs, nSamples - 1);
    result.slack = zeros(nOutputs, nSamples - 1);
    result.disturbance = zeros(nSamples, 2);
    result.measurementNoise = scenario.measurementNoise.';

    for k = 1:nSamples
        if linearPlant
            trueMass = op.x + linearMassDeviation; % no clipping: the linear model may leave the physical range
            trueHeight = trueMass ./ (p.rho .* p.A);
            measured = trueHeight(1:2) + scenario.measurementNoise(:, k);
        else
            trueHeight = tankHeightsFromMasses(trueMass, p);
            measured = systemSense(trueMass, p) + scenario.measurementNoise(:, k);
        end
        result.disturbance(k, :) = disturbance.';

        measuredDeviation = measured - model.outputOffset;
        filterResult = kalmanFilter(model.kf, measuredDeviation, [], "dynamic", xPredicted, PPredicted, true);
        xFilteredAugmented = filterResult.xf(:, 1);
        PFiltered = filterResult.Pf(:, :, 1);
        xFiltered = xFilteredAugmented(1:nStates);
        if nFilterStates > nStates
            what = xFilteredAugmented(nStates + 1:end);
        else
            what = zeros(size(model.G, 2), 1);
        end
        if numel(what) ~= size(model.G, 2)
            error("runClosedLoopSimulation:disturbanceEstimate", "The estimator disturbance state count does not match the prediction model.");
        end

        result.trueHeights(k, :) = trueHeight.';
        result.measuredOutput(k, :) = measured.';
        result.predictedOutput(k, :) = (model.outputOffset + model.C * xPredicted(1:nStates)).';
        result.filteredOutput(k, :) = (model.outputOffset + model.C * xFiltered).';
        result.stateEstimate(:, k) = xFilteredAugmented;

        if k == nSamples
            break;
        end

        R = getReferenceHorizon(sim, model, referenceTrajectory, useScheduledReference, k, controller.mpc.N);
        constraints = buildInputConstraints(controller, sim, uPrevious);
        [Ustar, uApply, info] = solveController(controller, xFiltered, what, R, uPrevious, constraints);
        validateSolution(controller, sim, Ustar, uApply, info, xFiltered, what, R, uPrevious, constraints);

        result.inputDeviation(:, k) = uApply;
        if string(controller.name) == "P10"
            result.slack(:, k) = info.slack;
        end
        result.pumpFlow(:, k) = max(nominalInput + uApply, 0);
        appliedInputDeviation = result.pumpFlow(:, k) - nominalInput;

        if linearPlant
            plant = model.linearPlant; % ZOH discretization of the Ch. 5 model, inputs and disturbances held over Ts
            linearMassDeviation = plant.A * linearMassDeviation + plant.B * appliedInputDeviation + plant.E * (disturbance - op.d);
        else
            odeOptions = odeset("NonNegative", 1:4);
            [~, intervalState] = ode45(@(t, x) quadrupleTankProcess(t, x, result.pumpFlow(:, k), disturbance, p), [sim.t(k), sim.t(k + 1)], trueMass, odeOptions);
            trueMass = max(intervalState(end, :).', 0);
        end
        decay = exp(-p.disturbanceRate .* sim.Ts);
        disturbanceStd = p.disturbanceSigma .* sqrt((1 - decay.^2) ./ (2 .* p.disturbanceRate));
        disturbance = sim.initialDisturbance + decay .* (disturbance - sim.initialDisturbance) + disturbanceStd .* scenario.disturbanceNoise(:, k);

        xPredicted = model.kf.A * xFilteredAugmented + model.kf.B * appliedInputDeviation;
        PPredicted = model.kf.A * PFiltered * model.kf.A.' + model.kf.G * model.kf.Q * model.kf.G.';
        PPredicted = (PPredicted + PPredicted.') / 2;
        uPrevious = uApply;
    end

    result.output = result.trueHeights(:, 1:nOutputs).';
    result.outputMode = "absolute";
    result.input = result.inputDeviation;
    result.metrics = computeProblem11Metrics(result, sim);
end

function [Ustar, uApply, info] = solveController(controller, xhat, what, R, uPrevious, constraints)
    switch string(controller.name)
        case "P8"
            [Ustar, uApply, info] = mpc_compute(controller.mpc, xhat, what, R, uPrevious);
        case {"P9", "P10"}
            [Ustar, uApply, info] = mpc_compute_qp(controller.mpc, xhat, what, R, uPrevious, constraints);
        otherwise
            error("runClosedLoopSimulation:unknownController", "Unsupported controller '%s'.", char(controller.name));
    end
end

function validateSolution(controller, sim, Ustar, uApply, info, xhat, what, R, uPrevious, constraints)
    ctrl = controller.mpc;
    predictionTolerance = 1e-9;
    [~, Ypred] = mpc_predict(ctrl.A, ctrl.B, ctrl.C, ctrl.G, xhat, what, Ustar);
    if norm(Ypred(:) - (info.b + ctrl.Gamma * Ustar), inf) > predictionTolerance
        error("runClosedLoopSimulation:predictionMismatch", "Recursive and batch output predictions do not match.");
    end

    if string(controller.name) == "P8"
        uGain = ctrl.Lx * xhat + ctrl.Lw * what + ctrl.LR * R + ctrl.Lu * uPrevious;
        if norm(uApply - uGain, inf) > predictionTolerance
            error("runClosedLoopSimulation:gainMismatch", "The computed input does not match the affine control law.");
        end
    elseif any(string(controller.name) == ["P9", "P10"])
        if info.exitflag <= 0
            error("runClosedLoopSimulation:solverFailure", "The QP solver failed with exit flag %d.", info.exitflag);
        end
        tolerance = 1e-6;
        plannedInputIncrements = ctrl.Lambda * Ustar;
        if any(Ustar < constraints.l - tolerance) || any(Ustar > constraints.u + tolerance)
            error("runClosedLoopSimulation:constraintViolation", "%s returned an input plan that violates its constraints.", char(controller.name));
        end
        if string(controller.name) == "P9"
            if any(plannedInputIncrements < constraints.bl - tolerance) || any(plannedInputIncrements > constraints.bu + tolerance)
                error("runClosedLoopSimulation:constraintViolation", "%s returned an input plan that violates its constraints.", char(controller.name));
            end
        else
            d = ctrl.I0 * uPrevious;
            rateLower = -constraints.maxChange + d;
            rateUpper = constraints.maxChange + d;
            c = R - info.b;
            outputError = ctrl.Gamma * Ustar - c;
            if numel(info.eta) ~= ctrl.nSlackVariables || ...
                    any(plannedInputIncrements < rateLower - tolerance) || ...
                    any(plannedInputIncrements > rateUpper + tolerance) || ...
                    any(info.eta < -tolerance) || ...
                    any(outputError > ctrl.gammaStack + info.eta + tolerance) || ...
                    any(outputError < -ctrl.gammaStack - info.eta - tolerance)
                error("runClosedLoopSimulation:constraintViolation", "%s returned a plan that violates its rate or soft-output constraints.", char(controller.name));
            end
        end
    end
end

function constraints = buildInputConstraints(controller, sim, uPrevious)
    constraints = struct();
    controllerName = string(controller.name);
    if ~any(controllerName == ["P9", "P10"])
        return;
    end
    if ~isfield(sim, "inputMin") || ~isfield(sim, "inputMax") || ~isfield(sim, "maxInputChange")
        error("runClosedLoopSimulation:missingInputConstraints", "%s requires sim.inputMin, sim.inputMax, and sim.maxInputChange.", char(controllerName));
    end

    ctrl = controller.mpc;
    nominalInput = [sim.F1; sim.F2];
    constraints.l = repmat(sim.inputMin - nominalInput, ctrl.N, 1);
    constraints.u = repmat(sim.inputMax - nominalInput, ctrl.N, 1);
    maxChange = repmat(sim.maxInputChange, ctrl.N, 1);
    if controllerName == "P9"
        constraints.A = ctrl.Lambda;
        constraints.bl = -maxChange + ctrl.I0 * uPrevious;
        constraints.bu = maxChange + ctrl.I0 * uPrevious;
    else
        constraints.maxChange = maxChange;
    end
end

function [referenceTrajectory, useScheduledReference] = prepareReference(sim, model, nSamples, referenceTrajectory)
    useScheduledReference = isempty(referenceTrajectory) && isfield(sim, "knownStepTime") && isfield(sim, "unknownStepTime");
    if isempty(referenceTrajectory)
        if useScheduledReference
            referenceTrajectory = makeReferenceTrajectory(sim);
        elseif isfield(sim, "reference")
            referenceTrajectory = repmat(sim.reference(:), 1, nSamples);
        else
            referenceTrajectory = repmat(model.outputOffset(:), 1, nSamples);
        end
    end

    if ~isequal(size(referenceTrajectory), [size(model.C, 1), nSamples])
        error("runClosedLoopSimulation:referenceDimensions", "The reference trajectory must have one column per time sample and one row per output.");
    end
end

function R = getReferenceHorizon(sim, model, referenceTrajectory, useScheduledReference, k, horizon)
    indices = min(k + (1:horizon), size(referenceTrajectory, 2));
    if useScheduledReference
        horizonReference = referenceForHorizon(sim, model, k, horizon);
    else
        horizonReference = referenceTrajectory(:, indices);
    end
    R = reshape(horizonReference, [], 1);
end

function reference = makeReferenceTrajectory(sim)
    reference = repmat(sim.reference(:), 1, sim.N);
    reference(sim.knownStepOutput, sim.t >= sim.knownStepTime) = sim.reference(sim.knownStepOutput) * (1 + sim.knownStepFraction);
    reference(sim.unknownStepOutput, sim.t >= sim.unknownStepTime) = sim.reference(sim.unknownStepOutput) * (1 + sim.unknownStepFraction);
end

function horizonReference = referenceForHorizon(sim, model, k, horizon)
    indices = min(k + (1:horizon), sim.N);
    horizonTimes = sim.t(indices);
    horizonReference = repmat(sim.reference(:), 1, horizon);
    announceKnownStep = ~isfield(sim, "announceKnownStep") || sim.announceKnownStep;
    if sim.t(k) >= sim.knownStepTime || announceKnownStep
        horizonReference(sim.knownStepOutput, horizonTimes >= sim.knownStepTime) = sim.reference(sim.knownStepOutput) * (1 + sim.knownStepFraction);
    end

    announceUnknownStep = isfield(sim, "announceUnknownStep") && sim.announceUnknownStep;
    if sim.t(k) >= sim.unknownStepTime || announceUnknownStep
        horizonReference(sim.unknownStepOutput, horizonTimes >= sim.unknownStepTime) = sim.reference(sim.unknownStepOutput) * (1 + sim.unknownStepFraction);
    end
    horizonReference = horizonReference - model.outputOffset(:);
end

function nominalInput = nominalInputFor(sim, nInputs)
    nominalInput = [sim.F1; sim.F2];
    if numel(nominalInput) ~= nInputs
        error("runClosedLoopSimulation:inputDimensions", "The nominal input count must match the model.");
    end
end

function metrics = computeProblem11Metrics(result, sim)
    errorSignal = result.trueHeights(:, 1:2).' - result.reference;
    metrics.iae = sum(abs(errorSignal), 2) * sim.Ts;
    metrics.rmse = sqrt(mean(errorSignal.^2, 2));
    metrics.peakError = max(abs(errorSignal), [], 2);
    metrics.inputEffort = sum(result.inputDeviation.^2, 2) * sim.Ts;

    lowerViolation = max(sim.inputMin - result.pumpFlow, 0);
    upperViolation = max(result.pumpFlow - sim.inputMax, 0);
    metrics.inputViolationCount = nnz(lowerViolation > 1e-8 | upperViolation > 1e-8);
    metrics.maxInputViolation = max([lowerViolation(:); upperViolation(:); 0]);
    if strcmp(result.controller, "P10")
        metrics.slackIntegral = sum(result.slack, 2) * sim.Ts;
        metrics.maxSlack = max(result.slack, [], 2);
        metrics.totalSlackIntegral = sum(metrics.slackIntegral);
        metrics.peakSlack = max(metrics.maxSlack);
    else
        metrics.slackIntegral = nan(2, 1);
        metrics.maxSlack = nan(2, 1);
        metrics.totalSlackIntegral = nan;
        metrics.peakSlack = nan;
    end
end
