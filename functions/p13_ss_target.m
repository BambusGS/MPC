function zt = p13_ss_target(prm, p, zlb, d, umin, umax)
% P13_SS_TARGET  Steady-state target calculation (upper layer of a two-layer
%   controller): the cheapest steady state (minimum F1 + F2) with lower levels
%   z >= zlb and umin <= u <= umax, for the disturbance estimate d and
%   parameters p. Returns the target levels zt (2 x 1).
%   The pumped flow increases with both lower levels, so the cheapest steady
%   state holds as many levels at their bound as the input limits allow.
    a = p(1:4);  gam = p(5:6);
    q2z = @(q, i) (q./a(i)).^2/(2*prm.g);              % steady-state level from outflow
    q1b = a(1)*sqrt(2*prm.g*zlb(1));  q2b = a(2)*sqrt(2*prm.g*zlb(2));

    % Candidate 1: both levels at their bound
    u = [gam(1), 1-gam(2); 1-gam(1), gam(2)]\([q1b; q2b] - d);
    cand = {};
    if all(u >= umin - 1e-9 & u <= umax + 1e-9), cand{end+1} = {u, zlb}; end

    % Candidates 2-3: one level at its bound, the other input at a limit
    for ub = [umin(2), umax(2)]
        u1 = (q1b - (1-gam(2))*ub - d(1))/gam(1);
        q2 = gam(2)*ub + (1-gam(1))*u1 + d(2);
        z  = [zlb(1); q2z(max(q2, 0), 2)];
        if u1 >= umin(1) && u1 <= umax(1) && z(2) >= zlb(2) - 1e-9, cand{end+1} = {[u1; ub], z}; end %#ok<AGROW>
    end
    for ub = [umin(1), umax(1)]
        u2 = (q2b - (1-gam(1))*ub - d(2))/gam(2);
        q1 = gam(1)*ub + (1-gam(2))*u2 + d(1);
        z  = [q2z(max(q1, 0), 1); zlb(2)];
        if u2 >= umin(2) && u2 <= umax(2) && z(1) >= zlb(1) - 1e-9, cand{end+1} = {[ub; u2], z}; end %#ok<AGROW>
    end

    if isempty(cand)
        zt = zlb;                                         % no feasible steady state: keep the bound
        return
    end
    cost = cellfun(@(c) sum(c{1}), cand);
    [~, i] = min(cost);
    zt = cand{i}{2};
end
