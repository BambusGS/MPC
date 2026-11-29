function result = runClosedLoopSimulation(p, sim, model, controller, backend, seed)
    backend = lower(string(backend));
    if backend ~= "non-lin"
        error("problem11:unknownBackend", "The linear backend is a placeholder until Problem 5 model creation is enabled.");
    end

    nSamples = sim.N;
    nominalInput = [sim.F1; sim.F2];
    nInputs = numel(nominalInput);
    nOutputs = numel(sim.reference);
    op = model.operatingPoint;

    rng(seed, "twister");
    scenario.initialHeightOffset = sim.initialHeightStdFraction .* op.h .* randn(4, 1);
    scenario.initialDisturbanceOffset = sim.initialDisturbanceStd .* randn(2, 1);
    scenario.measurementNoise = randn(2, sim.N) .* sqrt(diag(p.measurementCovariance));
    scenario.disturbanceNoise = randn(2, sim.N - 1);
    trueMass = op.x + p.rho .* p.A .* scenario.initialHeightOffset;
    disturbance = sim.initialDisturbance + scenario.initialDisturbanceOffset;

    xPredicted = zeros(size(model.A, 1), 1);
    PPredicted = model.kf.P0;
    uPrevious = zeros(nInputs, 1);

    result.seed = seed;
    result.backend = char(backend);
    result.model = char(model.name);
    result.controller = char(controller.name);
    result.t = sim.t;
    result.reference = makeReferenceTrajectory(sim);
    result.trueHeights = zeros(nSamples, 4);
    result.measuredOutput = zeros(nSamples, nOutputs);
    result.filteredOutput = zeros(nSamples, nOutputs);
    result.predictedOutput = zeros(nSamples, nOutputs);
    result.stateEstimate = zeros(size(model.A, 1), nSamples);
    result.pumpFlow = zeros(nInputs, nSamples - 1);
    result.inputDeviation = zeros(nInputs, nSamples - 1);
    result.disturbance = zeros(nSamples, 2);
    result.measurementNoise = scenario.measurementNoise.';

    for k = 1:nSamples
        trueHeight = trueMass ./ (p.rho .* p.A);
        measured = systemSense(trueMass, p) + scenario.measurementNoise(:, k);
        result.disturbance(k, :) = disturbance.';

        measuredDeviation = measured - model.outputOffset;
        filterResult = kalmanFilter(model.kf, measuredDeviation, [], "dynamic", xPredicted, PPredicted, true);
        xFiltered = filterResult.xf(:, 1);
        PFiltered = filterResult.Pf(:, :, 1);

        result.trueHeights(k, :) = trueHeight.';
        result.measuredOutput(k, :) = measured.';
        result.predictedOutput(k, :) = (model.outputOffset + model.C * xPredicted).';
        result.filteredOutput(k, :) = (model.outputOffset + model.C * xFiltered).';
        result.stateEstimate(:, k) = xFiltered;

        if k == nSamples
            break;
        end

        what = zeros(size(model.G, 2), 1);
        referenceHorizon = referenceForHorizon(sim, k);
        R = reshape(referenceHorizon - model.outputOffset, [], 1);
        constraints = buildInputConstraints(controller.mpc, sim, uPrevious);
        switch controller.name
            case "P8"
                [~, uApply] = mpc_compute(controller.mpc, xFiltered, what, R, uPrevious);
            case "P9"
                [Ustar, uApply] = mpc_compute_qp( ...
                    controller.mpc, xFiltered, what, R, uPrevious, constraints);
            % Add the P10 dead-band solve here when that controller is implemented.
            otherwise
                error("problem11:unknownController", "Unsupported controller '%s'.", controller.name);
        end

        if controller.name == "P9"
            tolerance = 1e-6;
            plannedInputIncrements = controller.mpc.Lambda * Ustar;
            if any(Ustar < constraints.l - tolerance) || any(Ustar > constraints.u + tolerance) || any(plannedInputIncrements < constraints.bl - tolerance) || any(plannedInputIncrements > constraints.bu + tolerance)
                error("problem11:constraintViolation", "%s returned an input plan that violates its constraints.", char(controller.name));
            end
        end

        result.inputDeviation(:, k) = uApply;
        result.pumpFlow(:, k) = nominalInput + uApply;

        odeOptions = odeset("NonNegative", 1:4);
        [~, intervalState] = ode45(@(t, x) quadrupleTankProcess(t, x, result.pumpFlow(:, k), disturbance, p), [sim.t(k), sim.t(k + 1)], trueMass, odeOptions);
        trueMass = intervalState(end, :).';
        decay = exp(-p.disturbanceRate .* sim.Ts);
        disturbanceStd = p.disturbanceSigma .* sqrt((1 - decay.^2) ./ (2 .* p.disturbanceRate));
        disturbance = sim.initialDisturbance + decay .* (disturbance - sim.initialDisturbance) + disturbanceStd .* scenario.disturbanceNoise(:, k);

        xPredicted = model.kf.A * xFiltered + model.kf.B * uApply;
        PPredicted = model.kf.A * PFiltered * model.kf.A.' + ...
            model.kf.G * model.kf.Q * model.kf.G.';
        PPredicted = (PPredicted + PPredicted.') / 2;
        uPrevious = uApply;
    end

    result.metrics = computeProblem11Metrics(result, sim);
end

function reference = makeReferenceTrajectory(sim)
    reference = repmat(sim.reference(:), 1, sim.N);
    reference(sim.knownStepOutput, sim.t >= sim.knownStepTime) = sim.reference(sim.knownStepOutput) * (1 + sim.knownStepFraction);
    reference(sim.unknownStepOutput, sim.t >= sim.unknownStepTime) = sim.reference(sim.unknownStepOutput) * (1 + sim.unknownStepFraction);
end

function horizonReference = referenceForHorizon(sim, k)
    indices = min(k + (1:sim.Np), sim.N);
    horizonTimes = sim.t(indices);
    horizonReference = repmat(sim.reference(:), 1, sim.Np);
    horizonReference(sim.knownStepOutput, horizonTimes >= sim.knownStepTime) = sim.reference(sim.knownStepOutput) * (1 + sim.knownStepFraction);

    if sim.t(k) >= sim.unknownStepTime
        horizonReference(sim.unknownStepOutput, horizonTimes >= sim.unknownStepTime) = sim.reference(sim.unknownStepOutput) * (1 + sim.unknownStepFraction);
    end
end

function constraints = buildInputConstraints(ctrl, sim, uPrevious)
    nominalInput = [sim.F1; sim.F2];
    constraints.l = repmat(sim.inputMin - nominalInput, ctrl.N, 1);
    constraints.u = repmat(sim.inputMax - nominalInput, ctrl.N, 1);
    constraints.A = ctrl.Lambda;
    maxChange = repmat(sim.maxInputChange, ctrl.N, 1);
    constraints.bl = -maxChange + ctrl.I0 * uPrevious;
    constraints.bu = maxChange + ctrl.I0 * uPrevious;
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
end
