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

    % Offset-free models (integrating disturbance states, Ch. 6) are the default.
    % sim.offsetFree = false gives the models without integrators (Ch. 11 comparison).
    offsetFree = ~isfield(sim, "offsetFree") || sim.offsetFree;
    model.offsetFree = offsetFree;
    model.biasStates = [];

    % Linearized physical model (Ch. 5), used as plant by the "linear" backend.
    model.linearPlant = [];
    if isfield(artifacts, "disc") && ~isempty(artifacts.disc) && isfield(artifacts.disc, "det")
        model.linearPlant = artifacts.disc.det;
    end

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

            if ~isfield(artifacts, "markov") || isempty(artifacts.markov)
                error("buildModel:missingMarkov", "P4 Markov parameters are missing. Run problem4_main.m first.");
            end
            if ~isfield(artifacts, "Q_id") || isempty(artifacts.Q_id)
                error("buildModel:missingQid", "P4 noise model Q_id is missing. Run problem6_noise_tuning.m after problem4_main.m.");
            end
            if modelIndex ~= 2
                error("buildModel:p4ModelIndex", "Q_id is tuned for the 25%% step model (sim.p4ModelIndex = 2).");
            end

            % Balanced 4-state realization from the Hankel matrix (Ch. 6),
            % the same coordinates in which Q_id was tuned.
            [Aid, Bid, Cid, Did] = markov2dss(artifacts.markov(:, :, :, modelIndex));
            if norm(Did, "fro") > 1e-9
                error("buildModel:p4DirectFeedthrough", "The P4 prediction model must have zero direct feedthrough.");
            end
            nId = size(Aid, 1);
            if ~isequal(size(artifacts.Q_id), [nId, nId])
                error("buildModel:p4EstimatorOrder", "Q_id is %dx%d but the realization has %d states.", size(artifacts.Q_id, 1), size(artifacts.Q_id, 2), nId);
            end

            % Offset-free model (Ch. 6): integrating input biases N,
            % X_{k+1} = A X_k + B (U_k + N_k), N_{k+1} = N_k. The bias is part
            % of A so that the MPC prediction carries it over the horizon.
            nU = size(Bid, 2);
            if offsetFree
                A = [Aid, Bid; zeros(nU, nId), eye(nU)];
                B = [Bid; zeros(nU, nU)];
                C = [Cid, zeros(size(Cid, 1), nU)];
                Qkf = blkdiag(artifacts.Q_id, diag(p.offsetSigma .^ 2));
                model.biasStates = nId + (1:nU);
                model.description = sprintf("Problem 4, %.0f%% step model, offset-free", stepPercent(modelIndex));
            else
                A = Aid;
                B = Bid;
                C = Cid;
                Qkf = artifacts.Q_id;
                model.description = sprintf("Problem 4, %.0f%% step model", stepPercent(modelIndex));
            end
            n = size(A, 1);

            model.A = A;
            model.B = B;
            model.C = C;
            model.G = zeros(n, 0);
            model.kf.A = A;
            model.kf.B = B;
            model.kf.C = C;
            model.kf.G = eye(n);
            model.kf.Q = Qkf;
            model.kf.R = p.measurementCovariance;
            model.kf.P0 = 10 * eye(n);
            model.kf.S = zeros(n, size(C, 1));

        case "P5"
            if ~isfield(artifacts, "disc") || isempty(artifacts.disc)
                error("buildModel:missingP5Model", "The P5 model is missing. Run main_problem5.m after problem4_main.m.");
            end
            disc = artifacts.disc;
            if ~isfield(disc, "Ts") || abs(disc.Ts - sim.Ts) > 1e-9
                error("buildModel:samplingTime", "The P5 model sampling time must match sim.Ts.");
            end
            if ~isfield(disc, "sdeN") || ~isfield(disc, "Rvv")
                error("buildModel:invalidP5Model", "The P5 model must contain sdeN and Rvv fields. Rerun main_problem5.m.");
            end

            % Offset-free mean-shift model (Ch. 6): [X; D; N] in R^8,
            % the OU disturbances D revert to the random-walk mean shift N.
            if offsetFree
                sdeN = disc.sdeN;
                n = size(sdeN.A, 1);
                model.biasStates = n - 1:n;
                model.description = "Problem 5, linearized model, offset-free";
            else
                sdeN = disc.sde; % OU disturbance states only, no mean shift
                n = size(sdeN.A, 1);
                model.description = "Problem 5, linearized model";
            end
            model.A = sdeN.A;
            model.B = sdeN.B;
            model.C = sdeN.C;
            model.G = zeros(n, 0);
            model.kf.A = sdeN.A;
            model.kf.B = sdeN.B;
            model.kf.C = sdeN.C;
            model.kf.G = eye(n);
            model.kf.Q = sdeN.Q;
            model.kf.R = disc.Rvv;
            model.kf.P0 = 10 * eye(n);
            model.kf.S = zeros(n, size(sdeN.C, 1));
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
