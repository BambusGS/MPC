function ocp = p13_eocp_build(mdl, prm, p, eco)
% P13_EOCP_BUILD  Economic OCP with soft minimum-level constraints, direct
%   multiple shooting.
%
%   min   sum_{j=0}^{N-1} c_k+j Ts/1000 (F1 + F2)_k+j                      pumping cost
%       + sum_{j=1}^{N} ( rhoL' eta_k+j + rhoQ/2 ||eta_k+j||^2 )          soft constraints
%       + 1/2 sum_{j=0}^{N-1} ||u_k+j - u_k+j-1||_S^2                     regularization
%   s.t.  x_k = x_k|k,  d_k+j = d_k|k,
%         x_k+j+1 = F(x_k+j, u_k+j, d_k+j; p)
%         z_k+j + eta_k+j >= zmin_k+j + backoff,   eta_k+j >= 0
%   The minimum level may change over the horizon (announced changes).
%         umin <= u_k+j <= umax
%
%   mdl.F is the nonlinear model (NEMPC) or the linearized model (LEMPC).
%   With the linear model the OCP is a convex QP (an LP plus quadratic terms).
    import casadi.*
    N  = eco.N;  nx = mdl.nx;  nd = mdl.nd;
    opti = casadi.Opti();

    X    = opti.variable(nx, N+1);
    U    = opti.variable(2, N);
    E    = opti.variable(2, N);
    x0   = opti.parameter(nx, 1);
    d    = opti.parameter(nd, 1);
    c    = opti.parameter(1, N);
    ukm1 = opti.parameter(2, 1);
    zlb  = opti.parameter(2, N);

    opti.subject_to(X(:, 1) == x0);
    for j = 1:N
        opti.subject_to(X(:, j+1) == mdl.F(X(:, j), U(:, j), d, p));
    end

    Z    = mdl.Cz*X(:, 2:end);
    dU   = [U(:, 1) - ukm1, U(:, 2:end) - U(:, 1:end-1)];
    phiE = prm.Ts/1000*(c*(U'*ones(2, 1)));
    phiS = eco.rhoL'*E*ones(N, 1) + 0.5*eco.rhoQ*sum(reshape(E, 2*N, 1).^2);
    phiR = 0.5*sum(reshape(chol(eco.S)*dU, 2*N, 1).^2);
    opti.minimize(phiE + phiS + phiR);

    opti.subject_to(repmat(eco.umin, 1, N) <= U <= repmat(eco.umax, 1, N));
    opti.subject_to(reshape(Z + E - zlb, 2*N, 1) >= 0);
    opti.subject_to(E(:) >= 0);
    opti.set_value(zlb, repmat(eco.zmin + eco.backoff, 1, N));

    p_opts = struct('print_time', 0);
    s_opts = struct('print_level', 0, 'tol', 1e-7, 'max_iter', 100, ...
                    'hessian_approximation', 'exact', 'warm_start_init_point', 'yes');
    opti.solver('ipopt', p_opts, s_opts);

    ocp.opti = opti;  ocp.X = X;  ocp.U = U;  ocp.E = E;
    ocp.x0 = x0;  ocp.d = d;  ocp.c = c;  ocp.ukm1 = ukm1;  ocp.zlb = zlb;
    ocp.N = N;  ocp.umin = eco.umin;  ocp.umax = eco.umax;
    ocp.Xguess = [];  ocp.Uguess = [];  ocp.Eguess = [];
    ocp.phiE = phiE;
end
