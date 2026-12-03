function [A,B,C,D,sv] = markov2dss(H,tol)
% MARKOV2DSS  Minimal balanced realization from Markov parameters (Hankel/SVD).
%
%   [A,B,C,D,sv] = markov2dss(H,tol)
%
%   H   : p x m x (L+1) array, H(:,:,1) = H_0 = D, H(:,:,i+1) = H_i = C*A^(i-1)*B
%   tol : relative tolerance, states with sv/sv(1) > tol are kept (default 1e-8)
%   sv  : all singular values of the Hankel matrix (for the plot)
%
%   Follows Lecture 5 (Realization), slides 28-34.

if nargin < 2, tol = 1e-8; end
[p,m,L1] = size(H);
L = L1 - 1;                 % number of Markov parameters H_1..H_L
N = floor(L/2);             % H_{N,N} uses H_1..H_{2N-1}, the shifted one up to H_{2N}

% Block Hankel matrix and the shifted Hankel matrix
Hk  = zeros(p*N, m*N);
Hks = zeros(p*N, m*N);
for r = 1:N
    for s = 1:N
        rows = (r-1)*p+1 : r*p;
        cols = (s-1)*m+1 : s*m;
        Hk(rows,cols)  = H(:,:,r+s);     % H_{r+s-1}, offset by one for H_0
        Hks(rows,cols) = H(:,:,r+s+1);   % H_{r+s}
    end
end

% SVD and order
[K,S,Lm] = svd(Hk);
sv = diag(S);
n  = sum(sv/sv(1) > tol);

K1 = K(:,1:n);
L1m = Lm(:,1:n);
S1h = diag(sqrt(sv(1:n)));
S1hi = diag(1./sqrt(sv(1:n)));

% Balanced realization
A = S1hi*K1'*Hks*L1m*S1hi;
B = S1h*L1m(1:m,:)';
C = K1(1:p,:)*S1h;
D = H(:,:,1);
end
