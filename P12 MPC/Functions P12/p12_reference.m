function z = p12_reference(scen, tk, tq)
% P12_REFERENCE  Set points zbar at the times tq, as known to the controller
%   at time tk. A step with known = true is announced in advance; otherwise
%   it is only seen once tk >= step time (as in Problem 11).
%   tk = inf returns the actual set-point trajectory.
    z = repmat(scen.z0, 1, numel(tq));
    for i = 1:numel(scen.steps)
        s = scen.steps(i);
        if s.known || tk >= s.t
            z(s.out, tq >= s.t) = s.value;
        end
    end
end
