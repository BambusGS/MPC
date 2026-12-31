% Problem 12 - Nonlinear MPC based on stochastic differential equations.
% Called from the "Problem 12" section of main.m. Uses createParameters and
% createSimSettingsCL (scenario A is the Problem 11 scenario) and writes
% figures, P12_results.txt and P12_results.mat to figures/.
% Settings (optional): P12_SETTINGS.runPemMC, P12_SETTINGS.runTuningCheck.

p12Root = fileparts(mfilename("fullpath"));
addpath(fullfile(p12Root, "functions"));
p12_check_casadi();
if ~exist("P12_SETTINGS", "var")
    P12_SETTINGS = struct("runPemMC", false, "runTuningCheck", true);
end
p12Cfg = P12_SETTINGS;
p12Cfg.figDir = fullfile(p12Root, "figures");
p12Par = createParameters();
P12_RESULTS = p12_run(p12Par, createSimSettingsCL(p12Par), p12Cfg);
clear p12Root p12Cfg p12Par
