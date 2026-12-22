function res = p13_closed_loop(prm, eco, scen, ctrl, noise)
% P13_CLOSED_LOOP  Closed-loop simulation of an economic or tracking MPC:
%   true SDE plant -> CD-EKF (CD-KF for a linear model) -> OCP -> plant.
%   ctrl.type = 'econ'  economic OCP (p13_eocp_build), price forecast c(t)
%   ctrl.type = 'track' tracking OCP (p12_ocp_build), set point zmin + backoff
%   The disturbance estimate passed to the OCP is projected onto d >= 0.
    Ts = prm.Ts;  Ns = round(scen.tf/Ts);  t = (0:Ns)*Ts;
    mdl = ctrl.mdl;  ocp = ctrl.ocp;  ocp.Xguess = [];  N = ocp.N;

    Fmean = repmat(prm.ds, 1, Ns);
    for i = 1:numel(scen.Fsteps)
        Fmean(scen.Fsteps(i).idx, t(1:Ns) >= scen.Fsteps(i).t) = scen.Fsteps(i).value;
    end

    res.t = t;  res.name = ctrl.name;  res.c = p13_price(eco, t);
    res.h = zeros(4, Ns+1);  res.F = zeros(2, Ns+1);  res.y = zeros(2, Ns+1);
    res.xf = zeros(mdl.nxa, Ns+1);  res.u = zeros(2, Ns);
    res.cpu = zeros(1, Ns);  res.iter = zeros(1, Ns);  res.ok = true(1, Ns);
    res.Fmean = Fmean;

    m = prm.rho*prm.A.*scen.h0;  F = scen.F0;
    x = ctrl.x0;  P = ctrl.P0;  ukm1 = scen.u0;
    zbar = repmat(eco.zmin + eco.backoff, 1, N);
    for k = 1:Ns+1
        h = m./(prm.rho*prm.A);
        y = h(1:2) + noise.v(:, k);
        [xf, Pf] = mdl.ekfFilter(x, P, y);
        xf = full(xf);  Pf = full(Pf);
        res.h(:, k) = h;  res.F(:, k) = F;  res.y(:, k) = y;  res.xf(:, k) = xf;
        if k == Ns+1, break; end

        dk = max(xf(5:6), 0);              % F3, F4 are inflows: project onto d >= 0
        if strcmp(ctrl.type, 'econ')
            ck = p13_price(eco, t(k) + (0:N-1)*Ts);
            [uk, ocp, info] = p13_eocp_solve(ocp, xf(1:4), dk, ck, ukm1);
        else
            [uk, ocp, info] = p12_ocp_solve(ocp, xf(1:4), dk, zbar, ukm1);
        end
        if ~info.ok, fprintf('  OCP not converged at k = %d: %s\n', k, info.status); end
        res.u(:, k) = uk;  res.cpu(k) = info.time;  res.iter(k) = info.iter;  res.ok(k) = info.ok;

        [m, F] = p12_plant_step(prm, m, F, uk, Fmean(:, k), noise.dW(:, :, k));
        [x, P] = mdl.ekfPredict(xf, Pf, uk, ctrl.p);
        x = full(x);  P = full(P);
        ukm1 = uk;
    end
    res.metrics = p13_metrics(res, prm, eco);
end
