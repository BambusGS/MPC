%% Setup
% Problem 5 uses the identified models of Problem 4 (step_sizes, estimated_params_shared, G_final).
% Run problem4_main.m first; this script does not clear the workspace.

addpath(fullfile(fileparts(mfilename("fullpath")), "functions"));
% Standalone script for Problem 5, to be merged into main.m later.

p = createParameters();
sim = createSimSettings(p);

%% Problem 5

% 5.1 Steady state and continuous-time linearized models
op = computeSteadyState([sim.F1; sim.F2], p.FMean, p); % Operating point
lin = computeJacobians(op, p);                         % Deterministic and piecewise model
aug = computeAugmentedModel(lin, p);                   % SDE model with disturbance states

% 5.2 Continuous-time transfer functions
trf = computeTransferFunctions(lin, p);

% 5.3 Comparison with the models identified from step responses (Problem 4)
% estimated_params_shared(:, step) = [K11, K12, K21, K22, T1, T2, T3, T4]
% (joint fit with shared time constants, Chapter 4)
ident.stepSizes = step_sizes;
ident.K = zeros(2, 2, numel(step_sizes));
ident.T = cell(1, numel(step_sizes));
for s = 1:numel(step_sizes)
    prm = estimated_params_shared(:, s);
    ident.K(:, :, s) = [prm(1), prm(2);
                        prm(3), prm(4)];
    % Time constants per element, [bottom tank, top tank] off the diagonal
    ident.T{s} = {prm(5),           [prm(5), prm(7)];
                  [prm(6), prm(8)], prm(6)};
end

cmp = compareIdentifiedModel(trf, ident);
disp(cmp);

% 5.4 Discrete-time models
disc = discretizeModels(lin, aug, p, sim.Ts);

% 5.5 Markov parameters (identical for all three models)
nMarkov = 90; % 90*Ts = 15 min
H = computeMarkovParameters(disc.det.A, disc.det.B, disc.det.C, nMarkov);

% Markov parameters of the identified models from Problem 4
Hid = cell(1, numel(G_final));
for s = 1:numel(G_final)
    [A, B, C] = ssdata(c2d(ss(G_final{s}), sim.Ts, "zoh"));
    Hid{s} = computeMarkovParameters(A, B, C, nMarkov);
end

plotMarkovParameters("Markov Parameters (T_s = 10 s)", sim.Ts, [{H}, Hid], "figures/problem5_markov_parameters.png", ...
    ["Linearized", "Identified 10%", "Identified 25%", "Identified 50%"]);
