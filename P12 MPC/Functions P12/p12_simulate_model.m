function h = p12_simulate_model(mdl, prm, p, x0, U, D)
% P12_SIMULATE_MODEL  Deterministic open-loop prediction of a model with
%   parameters p (RK4, mdl.F), from x0 with inputs U and disturbances D.
%   Returns the levels h (4 x N+1) at the sample times.
    N = size(U, 2);
    x = zeros(4, N+1);  x(:, 1) = x0;
    for k = 1:N
        x(:, k+1) = full(mdl.F(x(:, k), U(:, k), D(:, k), p));
    end
    h = x./(prm.rho*prm.A);
end
