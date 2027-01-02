%% Setup
clear;
clc;
close all;

projectRoot = fileparts(mfilename("fullpath"));
addpath(fullfile(projectRoot, "functions"));
addpath(fullfile(projectRoot, "Problem6_KF_Demo", "functions"));
% all functions live in the "functions" folder. Pass data in and return data out. Avoid relying on global variables.
% for some reason you need to run this script with F5, otherwise it does
%   not find the functions/ folder ¯\_(ツ)_/¯

% figures/ is not tracked by git, so create it on a fresh clone.
if ~exist(fullfile(projectRoot, "figures"), "dir")
    mkdir(fullfile(projectRoot, "figures"));
end

p = createParameters();
sim = createSimSettings(p);

%% Problem 1

%% Problem 2

rng(sim.randomSeed);

% Simulate the three nonlinear open-loop model variants.
deterministic = simulateDeterministic(p, sim);

rng(sim.randomSeed);
piecewise = simulatePiecewise(p, sim);

rng(sim.randomSeed);
sde = simulateSDE(p, sim);

% Full state is used only for diagnostic tank-height plots.
deterministicHeights = deterministic.x ./ (p.rho .* p.A.');
piecewiseHeights = piecewise.x ./ (p.rho .* p.A.');
sdeHeights = sde.x(:, 1:4) ./ (p.rho .* p.A.');


plotTankHeights("Problem 2: Constant Disturbances - Tank Heights", deterministic.t, deterministicHeights, "figures/problem2_deterministic_tanks.png");
plotPumpFlow("Problem 2: Constant Disturbances - Pump Inputs", sim.t, sim.input, "figures/problem2_deterministic_inputs.png", {"F1", "F2"});
plotPumpFlow("Problem 2: Constant Disturbances - Disturbance Flows", deterministic.t, deterministic.d.', "figures/problem2_deterministic_disturbances.png", {"F3", "F4"});

plotTankHeights("Problem 2: Piecewise-Constant Disturbances - Tank Heights", piecewise.t, piecewiseHeights, "figures/problem2_piecewise_tanks.png");
plotPumpFlow("Problem 2: Piecewise-Constant Disturbances - Pump Inputs", sim.t, sim.input, "figures/problem2_piecewise_inputs.png", {"F1", "F2"});
plotPumpFlow("Problem 2: Piecewise-Constant Disturbances - Disturbance Flows", piecewise.tPlot, piecewise.dPlot.', "figures/problem2_piecewise_disturbances.png", {"F3", "F4"});

plotTankHeights("Problem 2: SDE Disturbances - Tank Heights", sde.t, sdeHeights, "figures/problem2_sde_tanks.png");
plotPumpFlow("Problem 2: SDE Disturbances - Pump Inputs", sim.t, sim.input, "figures/problem2_sde_inputs.png", {"F1", "F2"});
plotPumpFlow("Problem 2: SDE Disturbances - Disturbance Flows", sde.t, sde.d.', "figures/problem2_sde_disturbances.png", {"F3", "F4"});

%% Problem 3
% four_tank_pid_P3.m clears the workspace (except RUN_MONTE_CARLO and
% MONTE_CARLO_RUNS), so the setup is restored afterwards.
run(fullfile(projectRoot, "four_tank_pid_P3.m"));

projectRoot = fileparts(mfilename("fullpath"));
addpath(fullfile(projectRoot, "functions"));
addpath(fullfile(projectRoot, "Problem6_KF_Demo", "functions"));
p = createParameters();
sim = createSimSettings(p);

%% Problem 4
run(fullfile(projectRoot, "problem4_main.m"));

%% Problem 5
% TODO: do not make figures, save them with problem5_ prefix instead to figures/
run(fullfile(projectRoot, "main_problem5.m"));

%% Problem 6, static and dynamic Kalman filters

run(fullfile(projectRoot, "main_problem6.m"));

% Noise model (Q_id) of the Problem 4 model, needed by Problems 8-11.
run(fullfile(projectRoot, "problem6_noise_tuning.m"));

%% Problem 7, simple known quadratic program (QP) solver test

% Solve: Quadratic Minimization with Linear Constraints and Bounds [MATLAB example]
%
%   min  phi = 1/2*x'*H*x + g'*x
%    x
%
%   H = [ 1 -1  1
%        -1  2 -2
%         1 -2  4]
%
%   g = [2; -3; 1]
%
% Subject to:
%
%   0 <= x <= 1
%   x1 + x2 + x3 = 1/2
%
% The equality constraint sum(x) = 1/2 is represented by:
%   1/2 <= [1 1 1]*x <= 1/2    so that it fits the required solver form

H = [1 -1  1;
    -1  2 -2;
     1 -2  4];

g = [2; -3; 1];

l = zeros(3, 1);
u = ones(3, 1);

A = ones(1, 3);
bl = 1/2;
bu = 1/2;

xinit = [];

[x, info] = qpsolver(H, g, l, u, A, bl, bu, xinit); % internal options exit

expectedX = [0; 0.5; 0]; % from MATLAB site
disp("QP solution:");
disp(x);

disp("QP solver info:");
disp(info);

assert(info.exitflag > 0, "QP solver failed.");
assert(norm(x - expectedX) < 1e-9, "QP solution is incorrect.");

disp("QP test passed.");

%% Problem 8
run(fullfile(projectRoot, "problem8.m"));

%% Problem 9
run(fullfile(projectRoot, "problem9.m"));

%% Problem 10
run(fullfile(projectRoot, "problem10.m"));

%% Problem 11
% Run all P4/P5 modes; only single mode creates animations.
p11Models = ["P4", "P5"];
p11Modes = ["single", "compare", "multi"];
% Print a large disclaimer, as this may take about 20 minutes to run all modes and models.
warning("WARNING: Running all Problem 11 modes and models may take about 20 minutes.");
for modeIndex = 1:numel(p11Modes)
    for modelIndex = 1:numel(p11Models)
        P11_SETTINGS = struct( ...
            "RUN_MODE", p11Modes(modeIndex), ...
            "MODEL", p11Models(modelIndex), ...
            "BACKEND", "non-lin", ...
            "DISPLAY_PLOTS", false, ...
            "OUTPUT_ANIMATION", p11Modes(modeIndex) == "single");
        fprintf("Running Problem 11: %s / %s...\n", char(p11Modes(modeIndex)), char(p11Models(modelIndex)));
        run(fullfile(projectRoot, "problem11.m"));
    end
end
clear P11_SETTINGS p11Models p11Modes modeIndex modelIndex