function model = buildModel(modelForm, p, sim, artifacts)
%BUILDMODEL Prepare a P4 or P5 model for MPC and nonlinear estimation.

    modelForm = upper(string(modelForm));
    if ~isscalar(modelForm) || ~any(modelForm == ["P4", "P5"])
        error("buildModel:modelForm", "modelForm must be 'P4' or 'P5'.");
    end

    if ~isstruct(artifacts) || ~isscalar(artifacts)
        error("buildModel:artifacts", "artifacts must be a scalar struct.");
    end

    op = computeSteadyState([sim.F1; sim.F2], p.FMean, p);
    model.name = char(modelForm);
    model.description = char(modelForm);
    model.outputOffset = op.z;
    model.operatingPoint = op;

    switch modelForm
        case "P4"
            if ~isfield(artifacts, "G_final") || isempty(artifacts.G_final)
                error("buildModel:missingP4Models", "P4 models are missing. Run problem4_main.m first.");
            end
            if ~isfield(sim, "p4ModelIndex")
                error("buildModel:missingP4ModelIndex", "sim.p4ModelIndex must select the identified P4 model to use.");
            end

            modelIndex = sim.p4ModelIndex;
            stepPercent = [10, 25, 50];
            if ~isscalar(modelIndex) || modelIndex < 1 || modelIndex > numel(artifacts.G_final) || modelIndex ~= floor(modelIndex)
                error("buildModel:p4ModelIndex", "sim.p4ModelIndex must select one of the identified P4 models.");
            end
            if numel(artifacts.G_final) ~= numel(stepPercent)
                error("buildModel:identifiedModelCount", "Expected the three identified Problem 4 models.");
            end

            identifiedModel = minreal(ss(artifacts.G_final{modelIndex})); % Minimize the identified model to 4 states, as described in ch4 and ch6
            [A, B, C, D] = ssdata(c2d(identifiedModel, sim.Ts, "zoh"));
            if norm(D, "fro") > 1e-9
                error("buildModel:p4DirectFeedthrough", "The P4 prediction model must have zero direct feedthrough.");
            end
            if size(A, 1) ~= 4
                error("buildModel:p4EstimatorOrder", "The minimal P4 model has %d states; the configured P4 estimator covariance requires four.", size(A, 1));
            end

            model.description = sprintf("Problem 4, %.0f%% step model", stepPercent(modelIndex));
            model.A = A;
            model.B = B;
            model.C = C;
            model.G = zeros(size(A, 1), 1);
            model.kf.A = A;
            model.kf.B = B;
            model.kf.C = C;
            model.kf.G = eye(size(A, 1));
            model.kf.Q = diag([15.0, 51.3, 26.3, 0.0]);
            model.kf.R = p.measurementCovariance;
            model.kf.P0 = 10 * eye(size(A, 1));
            model.kf.S = zeros(size(A, 1), size(C, 1));

        case "P5"
            if ~isfield(artifacts, "disc") || isempty(artifacts.disc)
                error("buildModel:missingP5Model", "The P5 model is missing. Run main_problem5.m after problem4_main.m.");
            end
            disc = artifacts.disc;
            if ~isfield(disc, "Ts") || abs(disc.Ts - sim.Ts) > 1e-9
                error("buildModel:samplingTime", "The P5 model sampling time must match sim.Ts.");
            end
            if ~isfield(disc, "det") || ~isfield(disc, "sde") || ~isfield(disc, "Rvv")
                error("buildModel:invalidP5Model", "The P5 model must contain det, sde, and Rvv fields.");
            end

            model.description = "Problem 5, linearized model";
            % Backend is linear stochastic, KF is linear stochastic too
            model.A = disc.sde.A;
            model.B = disc.sde.B;
            model.C = disc.sde.C;
            model.G = zeros(size(disc.sde.A, 1), 0);
            model.kf.A = disc.sde.A;
            model.kf.B = disc.sde.B;
            model.kf.C = disc.sde.C;
            model.kf.G = eye(size(disc.sde.A, 1));
            model.kf.Q = disc.sde.Q;
            model.kf.R = disc.Rvv;
            model.kf.P0 = 10 * eye(size(disc.sde.A, 1));
            model.kf.S = zeros(size(disc.sde.A, 1), size(disc.sde.C, 1));
    end

    validateModel(model);
end

function validateModel(model)
    n = size(model.A, 1);
    if size(model.A, 2) ~= n || size(model.B, 1) ~= n || size(model.C, 2) ~= n || size(model.G, 1) ~= n
        error("buildModel:predictionDimensions", "The prediction model matrices have incompatible dimensions.");
    end

    nFilter = size(model.kf.A, 1);
    if size(model.kf.A, 2) ~= nFilter || size(model.kf.B, 1) ~= nFilter || size(model.kf.C, 2) ~= nFilter || size(model.kf.G, 1) ~= nFilter || ...
            size(model.kf.Q, 1) ~= size(model.kf.Q, 2) || size(model.kf.Q, 1) ~= size(model.kf.G, 2) || size(model.kf.R, 1) ~= size(model.kf.R, 2) || ...
            size(model.kf.R, 1) ~= size(model.kf.C, 1)
        error("buildModel:filterDimensions", "The estimator model matrices have incompatible dimensions.");
    end
    if size(model.kf.A, 1) < n || size(model.kf.C, 1) ~= size(model.C, 1)
        error("buildModel:estimatorCompatibility", "The estimator must cover the prediction state and outputs.");
    end
    if size(model.kf.B, 2) ~= size(model.B, 2) || ~isequal(size(model.kf.P0), [nFilter, nFilter]) || ~isequal(size(model.kf.S), [size(model.kf.G, 2), size(model.kf.C, 1)]) || numel(model.outputOffset) ~= size(model.C, 1)
        error("buildModel:estimatorCompatibility", "The estimator inputs, initial covariance, cross covariance, and output offset must match the model.");
    end
    nExtraFilterStates = size(model.kf.A, 1) - n;
    if (nExtraFilterStates == 0 && any(model.G(:) ~= 0)) || (nExtraFilterStates > 0 && nExtraFilterStates ~= size(model.G, 2))
        error("buildModel:disturbanceDimensions", "The estimator disturbance states must match the prediction disturbance inputs.");
    end
end
