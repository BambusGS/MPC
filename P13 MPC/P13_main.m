clear; clc; close all;
casadiPath = 'C:\casadi-3.8.2-windows64-matlab2018b';
if ~isempty(casadiPath) && exist(casadiPath, 'dir'), addpath(casadiPath); end
try
    casadi.MX.sym('test');
catch
    error('P13:casadi', ['CasADi was not found. Download casadi-3.8.2-windows64-matlab2018b.zip from ', ...
          'https://github.com/casadi/casadi/releases, unzip it and set casadiPath to that folder.']);
end
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'Functions P13'));
addpath(fullfile(root, '..', 'P12 MPC', 'Functions P12'));
figDir = fullfile(root, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end
fid = fopen(fullfile(figDir, 'P13_results.txt'), 'w');

prm = p12_parameters();
eco = p13_parameters();
Ts  = prm.Ts;

%% Economic problem data
p12files = {fullfile(root, '..', 'P12 MPC', 'figures', 'P12_results.mat'), ...
            fullfile(root, '..', '..', 'Prob 12', 'figures', 'P12_results.mat'), ...
            fullfile(root, '..', '..', 'Prob 12', 'Latex', 'figures', 'P12_results.mat')};
[pC, pSrc] = p13_identified_parameters(prm, p12files);
zlb = eco.zmin + eco.backoff;
[uE, xE]   = p13_econ_steady_state(prm, pC, zlb, prm.ds);
[uEt, ~]   = p13_econ_steady_state(prm, prm.theta, zlb, prm.ds);
prmL       = prm;  prmL.us = uE;                     % linearization point of the LEMPC
mdlL       = p12_model(prmL, 'linear', 'int', pC);
p12_log(fid, '=== 13 Economic MPC: problem data ===\n');
p12_log(fid, 'Identified parameters (Problem 12): %s\n  from %s\n', mat2str(pC', 4), pSrc);
p12_log(fid, 'Minimum levels z_min = [%g %g] cm, back-off [%g %g] cm, input bounds [%g, %g] cm^3/s\n', ...
        eco.zmin, eco.backoff, eco.umin(1), eco.umax(1));
p12_log(fid, 'Economic steady state at z_min + back-off: u = [%.1f %.1f] cm^3/s (identified model), [%.1f %.1f] (true model)\n', uE, uEt);
p12_log(fid, '  pumped volume %.2f L per sample, versus %.2f L at the Problem 11 operating point u = [300 300]\n', ...
        sum(uE)*Ts/1000, sum(prm.us)*Ts/1000);
p12_log(fid, 'LEMPC linearization point: h = [%.2f %.2f %.2f %.2f] cm, time constants [%.1f %.1f %.1f %.1f] s\n\n', ...
        xE./(prm.rho*prm.A), sort(-1./eig(mdlL.lin.A)));

%% Controllers
mdlN  = p12_model(prm, 'nonlinear', 'int');
x0C   = [p12_steady_state(pC, prm.us, prm.ds, prm); prm.ds];
ocpN  = p13_eocp_build(mdlN, prm, pC, eco);
ocpL  = p13_eocp_build(mdlL, prm, pC, eco);
ocpT  = p12_ocp_build(mdlN, prm, pC, 24, eye(2), 5e-5*eye(2), eco.umin, eco.umax);
ctrlN = struct('name', 'NEMPC', 'type', 'econ',  'mdl', mdlN, 'ocp', ocpN, 'p', pC, 'x0', x0C, 'P0', prm.P0);
ctrlL = struct('name', 'LEMPC', 'type', 'econ',  'mdl', mdlL, 'ocp', ocpL, 'p', pC, 'x0', x0C, 'P0', prm.P0);
ctrlT = struct('name', 'Tracking NMPC', 'type', 'track', 'mdl', mdlN, 'ocp', ocpT, 'p', pC, 'x0', x0C, 'P0', prm.P0);

%% Open-loop economic OCP at t = 8 min (price rises from 1 to 3 at 10 min)
mdlTrue = p12_model(prm, 'nonlinear', 'ou');
tk = 8*60;
ck = p13_price(eco, tk + (0:eco.N-1)*Ts);
plans = struct('name', {}, 'z', {}, 'zNL', {}, 'U', {});
ctrls = {ctrlN, ctrlL};
for j = 1:2
    c = ctrls{j};  c.ocp.Xguess = [];
    [~, ~, info] = p13_eocp_solve(c.ocp, xE, prm.ds, ck, uE);
    hNL = p12_simulate_model(mdlTrue, prm, prm.theta, xE, info.Upred, repmat(prm.ds, 1, eco.N));
    plans(j).name = c.name;  plans(j).z = c.mdl.Cz*info.Xpred;
    plans(j).zNL = hNL(1:2, :);  plans(j).U = info.Upred;
    p12_log(fid, 'Open-loop OCP at t = 8 min, %s: %d iterations, %.3f s, predicted cost %.2f, max |z_pred - z_true| = %.2f cm\n', ...
            c.name, info.iter, info.time, info.costPred, max(max(abs(plans(j).z - plans(j).zNL))));
end
p13_plot_plan((0:eco.N)*Ts, plans, ck, eco, 'Open-loop economic OCP at t = 8 min', fullfile(figDir, 'P13_ocp_plan.png'));
close all;
p12_log(fid, '\n');

%% Closed-loop simulations with two price profiles
scen.tf = 60*60;  scen.h0 = prm.hs;  scen.F0 = prm.ds;  scen.u0 = prm.us;
scen.Fsteps = struct('t', {35*60}, 'idx', {1}, 'value', {prm.ds(1) - 25});
noise = p12_noise(prm, round(scen.tf/Ts), 313);

profiles = {'slow', 'fast'};  tBlocks = [10*60, 2*60];
res = cell(1, 2);
for s = 1:2
    ecoS = eco;  ecoS.tBlock = tBlocks(s);
    fprintf('Closed loop, %s price profile ...\n', profiles{s});
    res{s} = [p13_closed_loop(prm, ecoS, scen, ctrlN, noise), ...
              p13_closed_loop(prm, ecoS, scen, ctrlL, noise), ...
              p13_closed_loop(prm, ecoS, scen, ctrlT, noise)];
    p13_plot_closed_loop(res{s}, ecoS, sprintf('Economic MPC, price blocks of %d min', tBlocks(s)/60), ...
                         fullfile(figDir, sprintf('P13_closed_loop_%s.png', profiles{s})));
    p13_plot_disturbance(res{s}, sprintf('Disturbance estimates, price blocks of %d min', tBlocks(s)/60), ...
                         fullfile(figDir, sprintf('P13_disturbance_%s.png', profiles{s})));
    close all;
end

%% Comparison
p12_log(fid, '=== 13 Closed-loop comparison (60 min) ===\n');
p12_log(fid, '%-6s %-14s | %8s | %7s | %8s | %7s | %-15s | %-13s | %-13s | %-15s | %4s\n', 'Price', 'Controller', ...
        'Cost', 'vs trk', 'Water[L]', 'c_avg', 'IAV h1,h2[cm s]', 'max viol[cm]', 'below [%]', 'CPU mean/max[s]', 'fail');
for s = 1:2
    cT = res{s}(3).metrics.cost;
    for j = 1:3
        mt = res{s}(j).metrics;
        p12_log(fid, '%-6s %-14s | %8.1f | %6.2f%% | %8.1f | %7.3f | %7.1f %7.1f | %5.2f %5.2f   | %5.1f %5.1f   | %6.3f %6.3f   | %4d\n', ...
                profiles{s}, res{s}(j).name, mt.cost, 100*(mt.cost - cT)/cT, mt.water, mt.price, mt.iav, ...
                mt.maxViol, mt.fracBelow, mt.cpuMean, mt.cpuMax, mt.nFail);
    end
end
for s = 1:2
    for j = 1:3
        r = res{s}(j);  idxL = r.t > 45*60;
        p12_log(fid, '%s, %-14s: mean level over 45-60 min = [%.2f %.2f] cm, mean(d_hat - d) F3,F4 = [%.2f %.2f] cm^3/s\n', ...
                profiles{s}, r.name, mean(r.h(1:2, idxL), 2), mean(r.xf(5:6, idxL) - r.F(:, idxL), 2));
    end
end
fclose(fid);

resSlow = res{1};  resFast = res{2};
save(fullfile(figDir, 'P13_results.mat'), 'prm', 'eco', 'pC', 'uE', 'xE', 'plans', 'resSlow', 'resFast', 'scen', '-v7');
fprintf('Figures, P13_results.txt and P13_results.mat saved in %s\n', figDir);
