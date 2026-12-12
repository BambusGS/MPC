function mdl = p12_model(prm, dynType, distType, pLin)
% P12_MODEL  CasADi functions of the continuous-discrete stochastic model
%
%   dxa(t) = fa(xa(t), u(t), p) dt + sigma_a dw(t),   xa = [m; d]
%   y(tk)  = C xa(tk) + v(tk),                        v ~ N(0, R)
%
%   dynType : 'nonlinear'  mass balances (p12_drift)
%             'linear'     linearization at (xs(pLin), us, ds), evaluated once
%   distType: 'ou'   dd = aF (ds - d) dt + sigD dw   (true structure)
%             'int'  dd = sigD dw                   (integrating disturbance)
%
%   Functions (all with the parameter vector p = [a1..a4; gamma1; gamma2]):
%     f(x,u,d,p)              mass-balance drift (used by the OCP)
%     F(x,u,d,p)              RK4 integration of f over one sample Ts
%     ekfPredict(xa,P,u,p)    CD-EKF prediction: RK4 on mean and covariance ODEs
%     ekfFilter(xa,P,y)       CD-EKF measurement update and -log p(y_k|Y_k-1)
%     pemStep(s,y,u,p)        filter + predict + accumulate V_ML (for mapaccum)
    import casadi.*
    nx = 4;  nd = 2;  nxa = nx + nd;  ny = 2;
    h  = prm.Ts/prm.M;

    x  = MX.sym('x', nx);   u = MX.sym('u', 2);   d = MX.sym('d', nd);
    p  = MX.sym('p', 6);    xa = MX.sym('xa', nxa);
    P  = MX.sym('P', nxa, nxa);  y = MX.sym('y', ny);

    % Drift of the mass balances
    fNL = p12_drift(x, u, d, p, prm);
    if strcmp(dynType, 'linear')
        xs = p12_steady_state(pLin, prm.us, prm.ds, prm);
        J  = Function('J', {x, u, d, p}, {jacobian(fNL, x), jacobian(fNL, u), jacobian(fNL, d)});
        [Ac, Bc, Ec] = J(xs, prm.us, prm.ds, pLin);
        Ac = full(Ac);  Bc = full(Bc);  Ec = full(Ec);
        fx = Ac*(x - xs) + Bc*(u - prm.us) + Ec*(d - prm.ds) + 0*sum(p);
        mdl.lin = struct('A', Ac, 'B', Bc, 'E', Ec, 'xs', xs);
    else
        fx = fNL;
    end
    mdl.f = Function('f', {x, u, d, p}, {fx});

    % One-sample RK4 integrator (zero-order hold on u and d)
    xk = x;
    for j = 1:prm.M
        k1 = mdl.f(xk,          u, d, p);
        k2 = mdl.f(xk + h/2*k1, u, d, p);
        k3 = mdl.f(xk + h/2*k2, u, d, p);
        k4 = mdl.f(xk + h*k3,   u, d, p);
        xk = xk + h/6*(k1 + 2*k2 + 2*k3 + k4);
    end
    mdl.F = Function('F', {x, u, d, p}, {xk});

    % Disturbance-augmented drift and diffusion
    xm = xa(1:nx);  dm = xa(nx+1:nxa);
    if strcmp(distType, 'ou')
        fd = prm.aF.*(prm.ds - dm);
    else
        fd = 0*dm;
    end
    fa    = [mdl.f(xm, u, dm, p); fd];
    Aa    = jacobian(fa, xa);
    sigA  = diag([prm.sigM; prm.sigD]);
    rhs   = Function('rhs', {xa, P, u, p}, {fa, Aa*P + P*Aa' + sigA*sigA'});
    mdl.fa = Function('fa', {xa, u, p}, {fa});

    % CD-EKF prediction: dx/dt = fa, dP/dt = A P + P A' + sigma sigma'
    xk = xa;  Pk = P;
    for j = 1:prm.M
        [k1x, k1P] = rhs(xk,            Pk,            u, p);
        [k2x, k2P] = rhs(xk + h/2*k1x,  Pk + h/2*k1P,  u, p);
        [k3x, k3P] = rhs(xk + h/2*k2x,  Pk + h/2*k2P,  u, p);
        [k4x, k4P] = rhs(xk + h*k3x,    Pk + h*k3P,    u, p);
        xk = xk + h/6*(k1x + 2*k2x + 2*k3x + k4x);
        Pk = Pk + h/6*(k1P + 2*k2P + 2*k3P + k4P);
    end
    mdl.ekfPredict = Function('ekfPredict', {xa, P, u, p}, {xk, 0.5*(Pk + Pk')});

    % CD-EKF filtering (measurement is linear in the masses)
    C   = [diag(1./(prm.rho*prm.A(1:2))), zeros(2, nxa-2)];
    e   = y - C*xa;
    Re  = C*P*C' + prm.R;
    K   = (Re\(C*P))';
    IKC = eye(nxa) - K*C;
    Pf  = IKC*P*IKC' + K*prm.R*K';
    detRe = Re(1,1)*Re(2,2) - Re(1,2)*Re(2,1);
    nll = 0.5*(log(detRe) + e'*(Re\e) + ny*log(2*pi));
    mdl.ekfFilter = Function('ekfFilter', {xa, P, y}, {xa + K*e, Pf, e, Re, nll});

    % One step of the ML-PEM objective, s = [x_k|k-1; vec(P_k|k-1); V]
    s = MX.sym('s', nxa + nxa^2 + 1);
    [xf, Pf2, ~, ~, nllk] = mdl.ekfFilter(s(1:nxa), reshape(s(nxa+1:nxa+nxa^2), nxa, nxa), y);
    [xp, Pp] = mdl.ekfPredict(xf, Pf2, u, p);
    mdl.pemStep = Function('pemStep', {s, y, u, p}, {[xp; reshape(Pp, nxa^2, 1); s(end) + nllk]});

    mdl.C  = C;
    mdl.Cz = C(:, 1:nx);
    mdl.nx = nx;  mdl.nd = nd;  mdl.nxa = nxa;  mdl.ny = ny;
    mdl.dynType = dynType;  mdl.distType = distType;
end
