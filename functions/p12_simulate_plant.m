function sim = p12_simulate_plant(prm, m0, F0, U, Fmean, noise)
% P12_SIMULATE_PLANT  Open-loop stochastic simulation of the true plant.
%   U, Fmean: 2 x N inputs and disturbance means held over [t_k, t_k+1[.
%   Returns sample values at t_0..t_N: masses m, levels h, disturbances F
%   and measurements y = h(1:2) + v.
    N = size(U, 2);
    sim.t = (0:N)*prm.Ts;
    sim.m = zeros(4, N+1);  sim.F = zeros(2, N+1);
    m = m0;  F = F0;
    for k = 1:N+1
        sim.m(:, k) = m;  sim.F(:, k) = F;
        if k == N+1, break; end
        [m, F] = p12_plant_step(prm, m, F, U(:, k), Fmean(:, k), noise.dW(:, :, k));
    end
    sim.h = sim.m./(prm.rho*prm.A);
    sim.y = sim.h(1:2, :) + noise.v(:, 1:N+1);
    sim.U = U;  sim.Fmean = Fmean;
end
