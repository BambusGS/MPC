function res = p12_closed_loop(prm, scen, ctrl, noise)
% P12_CLOSED_LOOP  Closed-loop simulation: true SDE plant, CD-EKF (or CD-KF)
%   and bound-constrained OCP solved in a receding horizon.
%   At each t_k:  y_k -> filter -> x_k|k, d_k|k -> OCP -> u_k -> plant and
%   one-step prediction x_k+1|k.
    Ts = prm.Ts;  Ns = round(scen.tf/Ts);  t = (0:Ns)*Ts;
    mdl = ctrl.mdl;  ocp = ctrl.ocp;  ocp.Xguess = [];  N = ocp.N;

    Fmean = repmat(prm.ds, 1, Ns);
    for i = 1:numel(scen.Fsteps)
        Fmean(scen.Fsteps(i).idx, t(1:Ns) >= scen.Fsteps(i).t) = scen.Fsteps(i).value;
    end

    res.t = t;  res.name = ctrl.name;
    res.h = zeros(4, Ns+1);  res.F = zeros(2, Ns+1);  res.y = zeros(2, Ns+1);
    res.zref = zeros(2, Ns+1);  res.xf = zeros(mdl.nxa, Ns+1);  res.sdf = res.xf;
    res.u = zeros(2, Ns);  res.cpu = zeros(1, Ns);  res.iter = zeros(1, Ns);  res.ok = true(1, Ns);
    res.Fmean = Fmean;

    m = prm.rho*prm.A.*scen.h0;  F = scen.F0;
    x = ctrl.x0;  P = ctrl.P0;  ukm1 = prm.us;
    for k = 1:Ns+1
        h = m./(prm.rho*prm.A);
        y = h(1:2) + noise.v(:, k);
        [xf, Pf] = mdl.ekfFilter(x, P, y);
        xf = full(xf);  Pf = full(Pf);
        res.h(:, k) = h;  res.F(:, k) = F;  res.y(:, k) = y;
        res.xf(:, k) = xf;  res.sdf(:, k) = sqrt(max(diag(Pf), 0));
        res.zref(:, k) = p12_reference(scen, inf, t(k));
        if k == Ns+1, break; end

        zbar = p12_reference(scen, t(k), t(k) + (1:N)*Ts);
        [uk, ocp, info] = p12_ocp_solve(ocp, xf(1:4), xf(5:6), zbar, ukm1);
        if ~info.ok, fprintf('  OCP not converged at k = %d: %s\n', k, info.status); end
        res.u(:, k) = uk;  res.cpu(k) = info.time;  res.iter(k) = info.iter;  res.ok(k) = info.ok;

        [m, F] = p12_plant_step(prm, m, F, uk, Fmean(:, k), noise.dW(:, :, k));
        [x, P] = mdl.ekfPredict(xf, Pf, uk, ctrl.p);
        x = full(x);  P = full(P);
        ukm1 = uk;
    end
    res.metrics = p12_metrics(res, prm, ocp);
end
