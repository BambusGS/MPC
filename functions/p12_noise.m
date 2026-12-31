function noise = p12_noise(prm, N, seed)
% P12_NOISE  One realization of Wiener increments (true plant) and
%   measurement noise for N samples.
    rng(seed);
    nSub = round(prm.Ts/prm.dt);
    noise.dW = sqrt(prm.dt)*randn(2, nSub, N);
    noise.v  = chol(prm.R, 'lower')*randn(2, N+1);
end
