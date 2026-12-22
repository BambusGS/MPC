function [Ustar, uApply, info] = mpc_compute_qp(ctrl, xhat, what, R, uPrev, constraints)
%MPC_COMPUTE_QP Solve the same MPC cost with linear constraints or bounds constraints may contain l, u, A, bl, bu, and xinit for qpsolver

% Build the same online gradient as the unconstrained controller
xhat = xhat(:);
what = what(:);
R = R(:);
uPrev = uPrev(:);
if numel(xhat) ~= size(ctrl.Phi_x, 2) || numel(what) ~= ctrl.nDisturbances || numel(R) ~= size(ctrl.Gamma, 1) || numel(uPrev) ~= ctrl.nInputs
    error("mpc_compute_qp:inputDimensions", "Online MPC inputs have incompatible dimensions.");
end

b = ctrl.Phi_x * xhat + ctrl.Phi_w * what;
f = -(ctrl.Gamma' * ctrl.Qbar * (R - b)) - (ctrl.Lambda' * ctrl.Sbar * ctrl.I0 * uPrev);

if nargin < 6 || isempty(constraints)
    constraints = struct();
end

if isfield(ctrl, "Hsoft")
    if ~isstruct(constraints) || ~isfield(constraints, "l") || ~isfield(constraints, "u") || ~isfield(constraints, "maxChange")
        error("mpc_compute_qp:softConstraints", "Soft MPC requires input bounds and maxChange.");
    end
    if numel(constraints.l) ~= ctrl.nInputVariables || numel(constraints.u) ~= ctrl.nInputVariables || numel(constraints.maxChange) ~= ctrl.nInputVariables
        error("mpc_compute_qp:softConstraintDimensions", "Input constraint dimensions do not match the prediction horizon.");
    end
    if any(constraints.l(:) > constraints.u(:)) || any(constraints.maxChange(:) < 0)
        error("mpc_compute_qp:softConstraintBounds", "Input bounds must be ordered and maxChange must be nonnegative.");
    end

    c = R - b;
    d = ctrl.I0 * uPrev;
    f = [f; zeros(ctrl.nSlackVariables, 1)];
    maxChange = constraints.maxChange(:);
    l = [constraints.l(:); zeros(ctrl.nSlackVariables, 1)];
    u = [constraints.u(:); inf(ctrl.nSlackVariables, 1)];
    A = ctrl.Asoft;
    bl = [-maxChange + d; -inf(ctrl.nSlackVariables, 1); c - ctrl.gammaStack];
    bu = [maxChange + d; c + ctrl.gammaStack; inf(ctrl.nSlackVariables, 1)];
    xinit = [];
    H = ctrl.Hsoft;
else
    % Convert optional constraint fields to the qpsolver's expected arguments.
    l = [];
    u = [];
    A = [];
    bl = [];
    bu = [];
    xinit = [];
    if isfield(constraints, "l"), l = constraints.l; end
    if isfield(constraints, "u"), u = constraints.u; end
    if isfield(constraints, "A"), A = constraints.A; end
    if isfield(constraints, "xinit"), xinit = constraints.xinit; end
    if ~isempty(A)
        if ~isfield(constraints, "bl") || ~isfield(constraints, "bu")
            error("mpc_compute_qp:constraintBounds", "constraints.bl and constraints.bu are required when constraints.A is nonempty.");
        end
        bl = constraints.bl;
        bu = constraints.bu;
    end
    H = ctrl.H;
end

[solution, info] = qpsolver(H, f, l, u, A, bl, bu, xinit);
if info.exitflag <= 0
    error("mpc_compute_qp:solverFailure", "QP solver failed with exit flag %d.", info.exitflag);
end
if isfield(ctrl, "Hsoft")
    Ustar = solution(1:ctrl.nInputVariables);
    eta = solution(ctrl.nInputVariables + 1:end);
    info.eta = eta;
    info.slack = eta(1:ctrl.nOutputs);
else
    Ustar = solution;
end
uApply = Ustar(1:ctrl.nInputs);
info.b = b;
info.f = f;

end