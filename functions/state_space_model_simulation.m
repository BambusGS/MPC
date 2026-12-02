function result = state_space_model_simulation(A, B, C, G, Q, R, U, x0)
% STATE_SPACE_MODEL_SIMULATION  Simulate a discrete-time stochastic linear model
%
%   x_{k+1} = A x_k + B u_k + G w_k,   w_k ~ N(0, Q)
%   y_k     = C x_k + v_k,             v_k ~ N(0, R)
%
% Inputs:
%   A, B, C, G : discrete-time model matrices
%   Q, R       : process and measurement noise covariances
%   U          : m x N input sequence in deviation variables (u_0 ... u_{N-1})
%   x0         : initial state (default: zeros)
%
% Output (rows are samples k = 0 ... N-1):
%   result.x : states, result.y : noisy measurements,
%   result.z : noise-free outputs C x_k, result.w, result.v : noise samples
%
% Call rng(...) before this function for reproducible noise.

    n = size(A, 1);
    N = size(U, 2);
    if nargin < 8 || isempty(x0), x0 = zeros(n, 1); end

    % Noise samples, w = chol(Q)' * randn gives covariance Q
    w = sqrtCov(Q) * randn(size(Q, 1), N);
    v = sqrtCov(R) * randn(size(R, 1), N);

    x = zeros(n, N);
    x(:, 1) = x0;
    for k = 1:N-1
        x(:, k+1) = A*x(:, k) + B*U(:, k) + G*w(:, k);
    end

    z = C*x;
    result.x = x.';
    result.z = z.';
    result.y = (z + v).';
    result.w = w.';
    result.v = v.';
end

function L = sqrtCov(M)
    % Square root of a covariance matrix that also works for zero entries
    [V, D] = eig((M + M.')/2);
    L = V * sqrt(max(D, 0));
end
