function ctrl = mpc_design_soft(A, B, C, G, N, Q, S, Weta, gamma)
%MPC_DESIGN_SOFT Extend the input MPC design with penalized output-band slack.

p = size(C, 1);
if ~isequal(size(Weta), [p, p]) || norm(Weta - Weta', "fro") > 1e-10
    error("mpc_design_soft:slackWeight", "Weta must be symmetric and match the output dimension.");
end
if ~isscalar(gamma) || ~isfinite(gamma) || gamma < 0
    error("mpc_design_soft:deadZone", "gamma must be a finite nonnegative scalar.");
end
[~, cholFlag] = chol(Weta);
if cholFlag ~= 0
    error("mpc_design_soft:slackWeight", "Weta must be positive definite.");
end

ctrl = mpc_design(A, B, C, G, N, Q, S);
ctrl.gamma = gamma;
ctrl.Weta = Weta;
ctrl.nInputVariables = N * ctrl.nInputs;
ctrl.nSlackVariables = N * ctrl.nOutputs;
ctrl.gammaStack = gamma * ones(ctrl.nSlackVariables, 1);
ctrl.Hsoft = blkdiag(ctrl.H, kron(eye(N), Weta));
ctrl.Asoft = [ctrl.Lambda, zeros(ctrl.nInputVariables, ctrl.nSlackVariables); ctrl.Gamma, -eye(ctrl.nSlackVariables); ctrl.Gamma, eye(ctrl.nSlackVariables)];
end
