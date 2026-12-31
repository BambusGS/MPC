function [pC, src] = p13_identified_parameters(prm, files)
% P13_IDENTIFIED_PARAMETERS  Parameters identified by the ML-PEM of Problem 12.
%   Loads estSave.p from the first existing P12_results.mat in files. If none
%   is found, the Problem 12 identification experiment and PEM are repeated
%   (same inputs and noise seeds as P12_main.m).
    for i = 1:numel(files)
        if exist(files{i}, 'file')
            S = load(files{i}, 'estSave');
            if isfield(S, 'estSave')
                pC = S.estSave.p;  src = files{i};
                return
            end
        end
    end
    Nid = 720;
    rng(11);
    Uid = kron(200 + 200*rand(2, Nid/30), ones(1, 30));
    Uid(:, 1:30) = repmat(prm.us, 1, 30);
    noiseId = p12_noise(prm, Nid, 2);
    simId   = p12_simulate_plant(prm, prm.xs, prm.ds, Uid, repmat(prm.ds, 1, Nid), noiseId);
    est = p12_pem(p12_model(prm, 'nonlinear', 'ou'), prm, simId.y(:, 1:Nid), Uid, ...
                  [ones(4, 1); 0.5; 0.5], [0.5*ones(4, 1); 0.1; 0.1], [2*ones(4, 1); 0.9; 0.9]);
    pC  = est.p;  src = 'PEM repeated (P12_results.mat not found)';
end
