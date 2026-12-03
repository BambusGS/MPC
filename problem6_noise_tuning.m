%% PROBLEM 6 - NOISE MODEL OF THE PROBLEM 4 MODEL (tuning of Q_id)
% Run problem4_main.m first (needs markov, p, sim, x_ss, u_ss, y_ss, d_ss).
%
% Model:  X_{k+1} = A_id X_k + B_id U_k + w_k,   w_k ~ N(0, Q_id),  Q_id = diag(q1..q4)
%         Y_k     = C_id X_k + v_k,              v_k ~ N(0, R_vv)
% (noise on every state, G = I, as in Pannocchia and Rawlings 2003)
%
% Q_id is chosen such that the stationary covariance of the measured levels
% of the model, Cov(Y) = C_id P_id C_id' + R_vv with P_id = A_id P_id A_id' + Q_id,
% equals the covariance of the measured levels of the nonlinear plant.

addpath("functions");

%% 1. Minimal 4-state realization of the Problem 4 model (10 % steps)
[A_id, B_id, C_id, D_id, sv] = markov2dss(markov(:,:,:,1));
nx   = size(A_id, 1);
G_id = eye(nx);                    % noise on every state (G = I)
R_vv = p.measurementCovariance;    % sensor noise, same as in Problem 5

%% 2. Data: stochastic nonlinear plant at the operating point, no steps
rng(1);
sim_data = sim;
sim_data.tf = 10*3600;             % 10 h for reliable statistics
sim_data.dt = 0.5;
sim_data.initialState = x_ss;
sim_data.initialDisturbance = d_ss;
sim_data.input = repmat(u_ss, 1, 2);
plant = simulateSDE(p, sim_data);

idx    = 1:round(sim.Ts/sim_data.dt):numel(plant.t);
t_data = plant.t(idx);
y_data = plant.y(idx,:) - y_ss(:).';           % deviation from the operating point
Nd     = numel(idx);

CovY_plant = cov(y_data);
fprintf('Plant:  std(y1) = %.3f cm, std(y2) = %.3f cm, corr = %.3f\n', ...
    sqrt(diag(CovY_plant)), corrcoef2(CovY_plant));

%% 3. Linear equations M q = b
% Column i: entries [Var(y1); Var(y2); Cov(y1,y2)] of C_id P^(i) C_id',
% where P^(i) is the stationary covariance for unit noise on state i only.
M = zeros(3, nx);
for i = 1:nx
    Ei = zeros(nx);  Ei(i, i) = 1;
    Pi = dlyap(A_id, Ei);
    Yi = C_id * Pi * C_id';
    M(:, i) = [Yi(1,1); Yi(2,2); Yi(1,2)];
end
b = [CovY_plant(1,1) - R_vv(1,1);
     CovY_plant(2,2) - R_vv(2,2);
     CovY_plant(1,2)];

%% 4. Solve for nonnegative variances (3 equations, 4 unknowns: not unique)
opts = optimoptions('lsqlin', 'Display', 'off');
q    = lsqlin(eye(nx), zeros(nx,1), [], [], M, b, zeros(nx,1), [], [], opts);
Q_id = diag(q);
fprintf('Q_id = diag(%s)\n', sprintf('%.1f ', q));

% Check: stationary covariance of the model
P_id       = dlyap(A_id, G_id*Q_id*G_id');
CovY_model = C_id * P_id * C_id' + R_vv;
fprintf('Model:  std(y1) = %.3f cm, std(y2) = %.3f cm, corr = %.3f\n', ...
    sqrt(diag(CovY_model)), corrcoef2(CovY_model));

%% 5. Figure: simulated model vs plant
U0 = zeros(2, Nd);                 % constant pumps, deviation zero
rng(2);
model = state_space_model_simulation(A_id, B_id, C_id, G_id, Q_id, R_vv, U0);
fprintf('Sim.:   std(y1) = %.3f cm, std(y2) = %.3f cm, corr = %.3f\n', ...
    std(model.y), corrcoef2(cov(model.y)));

figure('Position',[100 100 800 450]);
tiledlayout(2,1);
show = t_data <= 2*3600;
for tank = 1:2
    nexttile; hold on; grid on;
    plot(t_data(show)/60, y_data(show,tank), 'LineWidth', 1.0);
    plot(t_data(show)/60, model.y(show,tank), 'LineWidth', 1.0);
    ylabel(sprintf('h_%d - h_{%d,s} [cm]', tank, tank));
    legend('Nonlinear plant (SDE)', 'Problem 4 model with Q_{id}', 'Location', 'best');
end
xlabel('Time [min]');
exportgraphics(gcf, "figures/problem6_noise_tuning_time.png", 'Resolution', 300);

%% Local helper function (no toolbox needed)
function r = corrcoef2(c)
    % Correlation coefficient from a 2x2 covariance matrix
    r = c(1,2)/sqrt(c(1,1)*c(2,2));
end
