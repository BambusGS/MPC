function out = p12_run(p, simCL, cfg)
% P12_RUN  Problem 12 - Nonlinear MPC based on stochastic differential equations.
%  12.1  Continuous-discrete stochastic model           p12_parameters, p12_drift, p12_model
%  12.2  Continuous-discrete extended Kalman filter     p12_model (ekfPredict, ekfFilter), p12_ekf_run
%  12.3  ML prediction-error method                     p12_pem
%  12.4  Bound-constrained NMPC (multiple shooting)     p12_ocp_build, p12_ocp_solve
%  12.5  Closed-loop simulations                        p12_closed_loop
%  12.6  Comparison with the linear MPC (Problem 11)    p12_metrics
%
%  p, simCL : createParameters, createSimSettingsCL (scenario A = Problem 11 scenario)
%  cfg      : figDir, runPemMC (extra PEM realizations, approx. 4 min),
%             runTuningCheck (scenario B with a larger input-rate weight, approx. 2 min)
%  out      : identified parameters and closed-loop results (used by Problem 13)
%  Requires CasADi. Runtime approx. 10 min.

figDir = cfg.figDir;
if ~exist(figDir, 'dir'), mkdir(figDir); end
fid = fopen(fullfile(figDir, 'P12_results.txt'), 'w');
runPemMC = cfg.runPemMC;
runTuningCheck = cfg.runTuningCheck;

prm = p12_parameters(p, simCL);
Ts  = prm.Ts;

%% 12.1 Continuous-discrete stochastic model
mdlTrue = p12_model(prm, 'nonlinear', 'ou');
mdlLin  = p12_model(prm, 'linear', 'ou', prm.theta);
lamA    = eig(mdlLin.lin.A);
p12_log(fid, '=== 12.1 Continuous-discrete model ===\n');
p12_log(fid, 'States xa = [m1..m4, F3, F4], inputs u = [F1, F2], measurements y = [h1, h2] + v\n');
p12_log(fid, 'Operating point: u_s = [%g %g] cm^3/s, d_s = [%g %g] cm^3/s\n', prm.us, prm.ds);
p12_log(fid, 'Steady-state levels h_s = [%.2f %.2f %.2f %.2f] cm\n', prm.hs);
p12_log(fid, 'Linearized time constants -1/lambda(A) = [%.1f %.1f %.1f %.1f] s\n\n', sort(-1./lamA));

%% 12.2 CD-EKF: test by simulation (scenario of Problem 6)
N   = 360;  t = (0:N)*Ts;
U   = repmat(prm.us, 1, N);
U(1, t(1:N) >= 10*60) = prm.us(1) + 30;           % +10 % on pump 1 at 10 min
U(2, t(1:N) >= 40*60) = prm.us(2) - 30;           % -10 % on pump 2 at 40 min
Fm  = repmat(prm.ds, 1, N);
Fm(1, t(1:N) >= 25*60) = prm.ds(1) + 30;          % unmeasured step in the mean of F3
noise = p12_noise(prm, N, 1);
simE  = p12_simulate_plant(prm, prm.rho*prm.A.*(prm.hs + 3), prm.ds, U, Fm, noise);
simE.Fmean = Fm;

mdlOU  = mdlTrue;
mdlINT = p12_model(prm, 'nonlinear', 'int');
x0hat  = [prm.xs; prm.ds];
ekfOU  = p12_ekf_run(mdlOU,  prm.theta, simE.y, U, x0hat, prm.P0);
ekfINT = p12_ekf_run(mdlINT, prm.theta, simE.y, U, x0hat, prm.P0);

estsE = struct('x', {ekfINT.xf, ekfOU.xf}, 'sd', {ekfINT.sdf, ekfOU.sdf}, ...
               'e', {ekfINT.e, ekfOU.e}, 'Re', {ekfINT.Re, ekfOU.Re}, ...
               'label', {'CD-EKF, integrating d', 'CD-EKF, OU d'});
p12_plot_ekf(simE, estsE, prm, 'CD-EKF on the nonlinear SDE plant (step in F_3 mean at 25 min)', ...
             fullfile(figDir, 'P12_ekf_states.png'));
p12_plot_innov(simE.t, estsE, 'CD-EKF innovations', fullfile(figDir, 'P12_ekf_innovations.png'));
close all;

idx = simE.t > 5*60;  idxL = simE.t > 40*60;
p12_log(fid, '=== 12.2 CD-EKF test (true parameters) ===\n');
p12_log(fid, '%-24s | %-27s | %-13s | %8s | %5s\n', 'Filter', 'RMSE h1..h4 [cm]', 'RMSE F3,F4', 'bias F3', 'NIS');
for j = 1:2
    xf  = estsE(j).x;
    eh  = xf(1:4, :)./(prm.rho*prm.A) - simE.h;
    eF  = xf(5:6, :) - simE.F;
    nis = zeros(1, N+1);
    for k = 1:N+1, nis(k) = estsE(j).e(:, k)'/estsE(j).Re(:, :, k)*estsE(j).e(:, k); end
    p12_log(fid, '%-24s | %6.3f %6.3f %6.3f %6.3f | %6.2f %6.2f | %8.2f | %5.2f\n', estsE(j).label, ...
            sqrt(mean(eh(:, idx).^2, 2)), sqrt(mean(eF(:, idx).^2, 2)), mean(eF(1, idxL)), mean(nis(idx)));
end
p12_log(fid, '(t > 5 min; bias of F3 over t > 40 min; NIS expected value 2)\n\n');

%% 12.3 ML prediction-error method
% Identification experiment: open-loop pump steps every 5 min, 2 h, true SDE plant
Nid = 720;
rng(11);
Uid = kron(200 + 200*rand(2, Nid/30), ones(1, 30));
Uid(:, 1:30) = repmat(prm.us, 1, 30);
noiseId = p12_noise(prm, Nid, 2);
simId   = p12_simulate_plant(prm, prm.xs, prm.ds, Uid, repmat(prm.ds, 1, Nid), noiseId);

p0 = [1.0*ones(4, 1); 0.5; 0.5];                   % initial guess
lb = [0.5*ones(4, 1); 0.1; 0.1];
ub = [2.0*ones(4, 1); 0.9; 0.9];
est = p12_pem(mdlOU, prm, simId.y(:, 1:Nid), Uid, p0, lb, ub);

p12_log(fid, '=== 12.3 ML prediction-error method ===\n');
p12_log(fid, 'Data: %d samples (Ts = %g s), IPOPT: %s, %d iterations, %.1f s\n', Nid, Ts, est.status, est.iter, est.time);
p12_log(fid, 'V_ML(p0) = %.2f, V_ML(p_true) = %.2f, V_ML(p_ML) = %.2f\n', full(est.Vfun(p0)), full(est.Vfun(prm.theta)), est.V);
p12_log(fid, '%-9s | %8s | %8s | %8s | %8s | %-19s | %6s\n', 'Param', 'True', 'Initial', 'p_ML', 'Std.err', '95 % CI', 'z');
for i = 1:numel(p0)
    p12_log(fid, '%-9s | %8.4f | %8.4f | %8.4f | %8.4f | [%7.4f, %7.4f] | %6.2f\n', ...
            strrep(prm.thetaNames{i}, '\', ''), prm.theta(i), p0(i), est.p(i), est.se(i), ...
            est.p(i) - 1.96*est.se(i), est.p(i) + 1.96*est.se(i), (est.p(i) - prm.theta(i))/est.se(i));
end
corrP = est.cov./(est.se*est.se');
p12_log(fid, 'Correlation (a1,gamma1) = %.2f, (a2,gamma2) = %.2f\n', corrP(1, 5), corrP(2, 6));
p12_plot_params(prm, est, p0, fullfile(figDir, 'P12_pem_parameters.png'));

% Validation: new input sequence and noise realization
Nv = 360;
rng(12);
Uv = kron(200 + 200*rand(2, Nv/30), ones(1, 30));
Uv(:, 1:30) = repmat(prm.us, 1, 30);
noiseV = p12_noise(prm, Nv, 21);
simV   = p12_simulate_plant(prm, prm.xs, prm.ds, Uv, repmat(prm.ds, 1, Nv), noiseV);
Dv     = repmat(prm.ds, 1, Nv);

pset   = {prm.theta, est.p, p0};
plabel = {'True model', 'Identified model', 'Initial guess'};
preds  = struct('h', {}, 'label', {});
p12_log(fid, '\nValidation data (%d samples): predictions of the true and the identified model\n', Nv);
p12_log(fid, '%-17s | %-23s | %-15s | %-15s | %8s\n', 'Model', 'Open-loop RMSE h1,h2', 'GOF h1,h2 [%]', '1-step RMSE', 'V_ML');
for j = 1:3
    hp = p12_simulate_model(mdlOU, prm, pset{j}, p12_steady_state(pset{j}, Uv(:, 1), prm.ds, prm), Uv, Dv);
    preds(j).h = hp;  preds(j).label = plabel{j};
    rOL = sqrt(mean((hp(1:2, :) - simV.y).^2, 2));
    gof = 100*(1 - sqrt(sum((simV.y - hp(1:2, :)).^2, 2))./sqrt(sum((simV.y - mean(simV.y, 2)).^2, 2)));
    r1  = p12_ekf_run(mdlOU, pset{j}, simV.y, Uv, [p12_steady_state(pset{j}, Uv(:, 1), prm.ds, prm); prm.ds], prm.P0pem);
    p12_log(fid, '%-17s | %10.3f %10.3f  | %6.1f %6.1f   | %6.3f %6.3f   | %8.1f\n', ...
            plabel{j}, rOL, gof, sqrt(mean(r1.e.^2, 2)), r1.nll);
end
dIdTrue = preds(2).h - preds(1).h;
p12_log(fid, 'Identified vs true model prediction: RMS difference h1..h4 = [%.3f %.3f %.3f %.3f] cm, max |diff| = %.3f cm\n\n', ...
        sqrt(mean(dIdTrue.^2, 2)), max(abs(dIdTrue(:))));
p12_plot_pem(simV, preds, 'Validation data: open-loop predictions (d = d_s, no noise)', ...
             fullfile(figDir, 'P12_pem_validation.png'));
close all;

if runPemMC
    p12_log(fid, 'Additional PEM realizations (same inputs, new noise):\n');
    for sd = 3:5
        nz = p12_noise(prm, Nid, sd);
        sm = p12_simulate_plant(prm, prm.xs, prm.ds, Uid, repmat(prm.ds, 1, Nid), nz);
        e2 = p12_pem(mdlOU, prm, sm.y(:, 1:Nid), Uid, p0, lb, ub);
        p12_log(fid, '  seed %d: p_ML = %s, z = %s\n', sd, mat2str(e2.p', 4), mat2str(((e2.p - prm.theta)./e2.se)', 2));
    end
    p12_log(fid, '\n');
end

%% 12.4 Bound-constrained NMPC (and LMPC in the same framework)
pC   = est.p;                                     % controller uses the identified model
Np   = 24;                                        % 4 min horizon, as Problem 11
Q    = eye(2);  S = 5e-5*eye(2);                  % Problem 11 weights (S on input rate)
umin = [50; 50];  umax = [500; 500];              % Problem 11 input bounds
mdlN = p12_model(prm, 'nonlinear', 'int');
mdlL = p12_model(prm, 'linear', 'int', pC);
ocpN = p12_ocp_build(mdlN, prm, pC, Np, Q, S, umin, umax);
ocpL = p12_ocp_build(mdlL, prm, pC, Np, Q, S, umin, umax);
x0C  = [p12_steady_state(pC, prm.us, prm.ds, prm); prm.ds];
ctrlN = struct('name', 'NMPC', 'mdl', mdlN, 'ocp', ocpN, 'p', pC, 'x0', x0C, 'P0', prm.P0);
ctrlL = struct('name', 'LMPC', 'mdl', mdlL, 'ocp', ocpL, 'p', pC, 'x0', x0C, 'P0', prm.P0);

% Scenario B (wide operating range): set points known in advance,
% unmeasured step in the mean of F3 at 45 min
scenB.name = 'B';  scenB.tf = 60*60;  scenB.z0 = [30; 60];
scenB.steps  = struct('t', {5*60, 5*60, 25*60, 25*60}, 'out', {1, 2, 1, 2}, ...
                      'value', {15, 30, 45, 80}, 'known', {true, true, true, true});
scenB.Fsteps = struct('t', {45*60}, 'idx', {1}, 'value', {prm.ds(1) + 30});
scenB.h0 = prm.hs;  scenB.F0 = prm.ds;

% Open-loop OCP solution at t = 4 min (set-point step 1 min ahead)
tk   = 4*60;
zbar = p12_reference(scenB, tk, tk + (1:Np)*Ts);
xk   = prm.xs;  dk = prm.ds;
predsO = struct('name', {}, 'z', {}, 'zNL', {}, 'U', {});
ctrls  = {ctrlN, ctrlL};
for j = 1:2
    c = ctrls{j};
    c.ocp.Xguess = [];
    [~, ~, info] = p12_ocp_solve(c.ocp, xk, dk, zbar, prm.us);
    hNL = p12_simulate_model(mdlTrue, prm, prm.theta, xk, info.Upred, repmat(dk, 1, Np));
    predsO(j).name = c.name;
    predsO(j).z    = c.mdl.Cz*info.Xpred;
    predsO(j).zNL  = hNL(1:2, :);
    predsO(j).U    = info.Upred;
    err = predsO(j).z - predsO(j).zNL;
    p12_log(fid, '=== 12.4 Open-loop OCP at t = 4 min (scenario B), %s: %d iterations, %.3f s, max |z_pred - z_true| = %.2f cm\n', ...
            c.name, info.iter, info.time, max(abs(err(:))));
end
p12_plot_prediction((0:Np)*Ts, predsO, zbar, 'Open-loop OCP solution at t = 4 min (scenario B)', ...
                    fullfile(figDir, 'P12_ocp_prediction.png'));
close all;
p12_log(fid, '\n');

%% 12.5 Closed-loop simulations
% Scenario A: the Problem 11 scenario of createSimSettingsCL (30 min, z = [30; 60] cm,
% unannounced step of z1 at 10 min, announced step of z2 at 20 min,
% random initial levels and disturbances).
scenA = p12_scenario_problem11(prm, simCL);

noiseA = p12_noise(prm, round(scenA.tf/Ts), 168);
noiseB = p12_noise(prm, round(scenB.tf/Ts), 268);
fprintf('Closed loop, scenario A ...\n');
resA = [p12_closed_loop(prm, scenA, ctrlN, noiseA), p12_closed_loop(prm, scenA, ctrlL, noiseA)];
fprintf('Closed loop, scenario B ...\n');
resB = [p12_closed_loop(prm, scenB, ctrlN, noiseB), p12_closed_loop(prm, scenB, ctrlL, noiseB)];

p12_plot_closed_loop(resA, prm, ocpN, 'Scenario A (Problem 11): NMPC vs LMPC', fullfile(figDir, 'P12_closed_loop_A.png'));
p12_plot_closed_loop(resB, prm, ocpN, 'Scenario B (wide range, F_3 step at 45 min): NMPC vs LMPC', ...
                     fullfile(figDir, 'P12_closed_loop_B.png'));
close all;

%% 12.6 Comparison NMPC vs LMPC
p12_log(fid, '=== 12.5/12.6 Closed-loop performance ===\n');
p12_log(fid, '%-3s %-5s | %-15s | %-13s | %-13s | %-17s | %6s | %-15s | %5s\n', 'Sc.', 'Ctrl', ...
        'IAE z1,z2 [cm s]', 'RMSE [cm]', 'Peak [cm]', 'sum|du|^2 [1e3]', 'bound', 'CPU mean/max [s]', 'fail');
allRes = {resA, resB};  scNames = {'A', 'B'};
for s = 1:2
    for j = 1:2
        mt = allRes{s}(j).metrics;
        p12_log(fid, '%-3s %-5s | %7.0f %7.0f | %6.3f %6.3f | %6.2f %6.2f | %8.1f %8.1f | %6d | %6.3f %7.3f | %5d\n', ...
                scNames{s}, allRes{s}(j).name, mt.iae, mt.rmse, mt.peak, mt.rom/1e3, mt.nBound, mt.cpuMean, mt.cpuMax, mt.nFail);
    end
end
for s = 1:2
    for j = 1:2
        r = allRes{s}(j);  idxS = r.t > r.t(end) - 5*60;
        p12_log(fid, 'Scenario %s, %s: mean error last 5 min z1,z2 = [%.3f %.3f] cm\n', ...
                scNames{s}, r.name, mean(r.h(1:2, idxS) - r.zref(:, idxS), 2));
    end
end
% Disturbance estimates: the integrating disturbance absorbs model errors
segs = {[5 30], [10 25], [30 45]};  segScen = [1 2 2];
for i = 1:numel(segs)
    r2 = allRes{segScen(i)};  idxS = r2(1).t > segs{i}(1)*60 & r2(1).t <= segs{i}(2)*60;
    p12_log(fid, 'Scenario %s, %2d-%2d min: mean(d_hat - d) F3,F4: NMPC [%6.2f %6.2f], LMPC [%6.2f %6.2f] cm^3/s\n', ...
            scNames{segScen(i)}, segs{i}, mean(r2(1).xf(5:6, idxS) - r2(1).F(:, idxS), 2), ...
            mean(r2(2).xf(5:6, idxS) - r2(2).F(:, idxS), 2));
end

if runTuningCheck
    S2 = 5e-3*eye(2);
    ocpN2 = p12_ocp_build(mdlN, prm, pC, Np, Q, S2, umin, umax);
    ocpL2 = p12_ocp_build(mdlL, prm, pC, Np, Q, S2, umin, umax);
    c2N = ctrlN;  c2N.ocp = ocpN2;  c2L = ctrlL;  c2L.ocp = ocpL2;
    fprintf('Closed loop, scenario B with S = 5e-3 ...\n');
    resB2 = [p12_closed_loop(prm, scenB, c2N, noiseB), p12_closed_loop(prm, scenB, c2L, noiseB)];
    p12_plot_closed_loop(resB2, prm, ocpN2, 'Scenario B with S = 5\cdot10^{-3} I: NMPC vs LMPC', ...
                         fullfile(figDir, 'P12_closed_loop_B_S5e-3.png'));
    close all;
    for j = 1:2
        mt = resB2(j).metrics;
        p12_log(fid, 'B, S = 5e-3, %s | IAE %7.0f %7.0f | RMSE %6.3f %6.3f | Peak %6.2f %6.2f | sum|du|^2 [1e3] %7.1f %7.1f | CPU %5.3f\n', ...
                resB2(j).name, mt.iae, mt.rmse, mt.peak, mt.rom/1e3, mt.cpuMean);
    end
end
fclose(fid);

estSave = rmfield(est, 'Vfun');
save(fullfile(figDir, 'P12_results.mat'), 'prm', 'simE', 'ekfOU', 'ekfINT', 'simId', 'estSave', ...
     'simV', 'preds', 'predsO', 'resA', 'resB', 'scenA', 'scenB', '-v7');
fprintf('Problem 12: figures, P12_results.txt and P12_results.mat saved in %s\n', figDir);

out.prm = prm;  out.pC = est.p;  out.est = estSave;
out.resA = resA;  out.resB = resB;
end
