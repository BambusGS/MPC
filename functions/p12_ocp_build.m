function ocp = p12_ocp_build(mdl, prm, p, N, Q, S, umin, umax)
% P12_OCP_BUILD  Bound-constrained OCP of the (N)MPC, direct multiple shooting.
%
%   min   1/2 sum_{j=1}^{N} ||z_k+j - zbar_k+j||_Q^2 + 1/2 sum_{j=0}^{N-1} ||u_k+j - u_k+j-1||_S^2
%   s.t.  x_k = x_k|k,   d_k+j = d_k|k   (disturbance held over the horizon)
%         x_k+j+1 = F(x_k+j, u_k+j, d_k+j; p)   (RK4, M steps per sample)
%         z_k+j = Cz x_k+j
%         umin <= u_k+j <= umax
%
%   mdl.F is the nonlinear model for the NMPC and the linearized model for
%   the LMPC; the OCP is otherwise identical.
    import casadi.*
    nx = mdl.nx;  nu = 2;  nd = mdl.nd;
    opti = casadi.Opti();

    X    = opti.variable(nx, N+1);
    U    = opti.variable(nu, N);
    x0   = opti.parameter(nx, 1);
    d    = opti.parameter(nd, 1);
    zbar = opti.parameter(2, N);
    ukm1 = opti.parameter(nu, 1);

    opti.subject_to(X(:, 1) == x0);
    for j = 1:N
        opti.subject_to(X(:, j+1) == mdl.F(X(:, j), U(:, j), d, p));
    end

    Z   = mdl.Cz*X(:, 2:end);
    dU  = [U(:, 1) - ukm1, U(:, 2:end) - U(:, 1:end-1)];
    phi = 0.5*sumsqr(chol(Q)*(Z - zbar)) + 0.5*sumsqr(chol(S)*dU);
    opti.minimize(phi);

    opti.subject_to(repmat(umin, 1, N) <= U <= repmat(umax, 1, N));

    p_opts = struct('print_time', 0);
    s_opts = struct('print_level', 0, 'tol', 1e-7, 'max_iter', 500, ...
                    'hessian_approximation', 'exact', 'warm_start_init_point', 'yes');
    opti.solver('ipopt', p_opts, s_opts);

    ocp.opti = opti;  ocp.X = X;  ocp.U = U;
    ocp.x0 = x0;  ocp.d = d;  ocp.zbar = zbar;  ocp.ukm1 = ukm1;
    ocp.N = N;  ocp.umin = umin;  ocp.umax = umax;
    ocp.Xguess = [];  ocp.Uguess = [];
end
