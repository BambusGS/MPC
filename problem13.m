% Problem 13 - Economic linear MPC and economic nonlinear MPC.
% Called from the "Problem 13" section of main.m, after Problem 12. Uses the
% parameters identified in Problem 12 (P12_RESULTS, or figures/P12_results.mat)
% and the Problem 11 scenario structure of createSimSettingsCL. Writes figures,
% P13_results.txt and P13_results.mat to figures/.

p13Root = fileparts(mfilename("fullpath"));
addpath(fullfile(p13Root, "functions"));
p12_check_casadi();
p13Cfg = struct("figDir", fullfile(p13Root, "figures"));
p13pC = [];
if exist("P12_RESULTS", "var"), p13pC = P12_RESULTS.pC; end
p13Par = createParameters();
P13_RESULTS = p13_run(p13Par, createSimSettingsCL(p13Par), p13Cfg, p13pC);
clear p13Root p13Cfg p13pC p13Par
