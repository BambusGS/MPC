function res = p12_ekf_run(mdl, p, Y, U, x0, P0)
% P12_EKF_RUN  Continuous-discrete extended Kalman filter on a data set.
%   Y: 2 x (N+1) measurements at t_0..t_N, U: 2 x N inputs on [t_k, t_k+1[.
%   x0, P0: x_0|-1 and P_0|-1. Returns filtered estimates x_k|k with
%   standard deviations, one-step predictions y_k|k-1, innovations e_k,
%   innovation covariances Re_k and the negative log-likelihood.
    N1 = size(Y, 2);  nxa = numel(x0);
    res.xf = zeros(nxa, N1);  res.sdf = zeros(nxa, N1);
    res.yp = zeros(2, N1);    res.e = zeros(2, N1);  res.Re = zeros(2, 2, N1);
    res.nll = 0;
    x = x0;  P = P0;
    for k = 1:N1
        res.yp(:, k) = mdl.C*x;
        [xf, Pf, e, Re, nll] = mdl.ekfFilter(x, P, Y(:, k));
        xf = full(xf);  Pf = full(Pf);
        res.xf(:, k)    = xf;
        res.sdf(:, k)   = sqrt(max(diag(Pf), 0));
        res.e(:, k)     = full(e);
        res.Re(:, :, k) = full(Re);
        res.nll         = res.nll + full(nll);
        if k == N1, break; end
        [x, P] = mdl.ekfPredict(xf, Pf, U(:, k), p);
        x = full(x);  P = full(P);
    end
end
