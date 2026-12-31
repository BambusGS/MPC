function est = p12_pem(mdl, prm, Y, U, p0, lb, ub)
% P12_PEM  Maximum-likelihood prediction-error method with the CD-EKF.
%
%   V_ML(p) = 1/2 sum_k [ ln det Re_k(p) + e_k(p)' Re_k(p)^-1 e_k(p) ] + N ny/2 ln(2 pi)
%   p_ML    = argmin V_ML(p)   s.t.  lb <= p <= ub
%
%   The CD-EKF recursion is written as one CasADi expression (mapaccum of
%   mdl.pemStep), so IPOPT receives exact gradients by automatic
%   differentiation. The covariance of p_ML is approximated by the inverse
%   Hessian of V_ML at the optimum.
%   Y: 2 x N measurements at t_0..t_N-1, U: 2 x N inputs on [t_k, t_k+1[.
    import casadi.*
    N   = size(Y, 2);
    nxa = mdl.nxa;
    p   = MX.sym('p', numel(p0));

    % Initial state: steady state of the model at the first input
    x0  = [p12_steady_state(p, U(:, 1), prm.ds, prm); prm.ds];
    s0  = [x0; reshape(prm.P0pem, nxa^2, 1); 0];
    acc = mdl.pemStep.mapaccum('acc', N);
    S   = acc(s0, Y, U, p);
    V   = S(end, end);

    opts = struct;
    opts.print_time = 0;
    opts.ipopt.print_level = 0;
    opts.ipopt.tol = 1e-8;
    opts.ipopt.max_iter = 200;
    opts.ipopt.hessian_approximation = 'exact';
    solver = nlpsol('pem', 'ipopt', struct('x', p, 'f', V), opts);

    tic;
    sol = solver('x0', p0, 'lbx', lb, 'ubx', ub);
    est.time = toc;
    st  = solver.stats();
    est.p      = full(sol.x);
    est.V      = full(sol.f);
    est.status = st.return_status;
    est.iter   = st.iter_count;

    Vfun   = Function('V', {p}, {V});
    [H, ~] = hessian(V, p);
    Hfun   = Function('H', {p}, {H});
    est.H   = full(Hfun(est.p));
    est.cov = inv(est.H);
    est.se  = sqrt(diag(est.cov));
    est.Vfun = Vfun;
end
