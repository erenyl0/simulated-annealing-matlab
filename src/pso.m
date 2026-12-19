function [gBestX, gBestF, curve] = pso(fitnessFcn, lb, ub, opts)
%PSO Particle Swarm Optimization (minimization), written from scratch.
%   [gBestX, gBestF, curve] = pso(fitnessFcn, lb, ub, opts)
%   fitnessFcn : handle, takes a 1xnVar row vector, returns a scalar
%   lb, ub     : 1xnVar lower / upper bounds
%   opts       : struct with fields
%                nParticles, maxIter, wMax, wMin, c1, c2, vMaxRatio
%   curve(t)   : best fitness found after iteration t (convergence curve)
%
%   Velocity update (inertia weight PSO, Shi & Eberhart 1998):
%   v = w*v + c1*r1.*(pBest - x) + c2*r2.*(gBest - x)
%   x = x + v

nVar = numel(lb);
nP   = opts.nParticles;
T    = opts.maxIter;
vMax = opts.vMaxRatio * (ub - lb);           % velocity limit per variable

% --- Initialization -------------------------------------------------------
X = lb + rand(nP, nVar) .* (ub - lb);        % random positions inside bounds
V = zeros(nP, nVar);                         % particles start at rest
F = zeros(nP, 1);
for i = 1:nP
    F(i) = fitnessFcn(X(i, :));
end

pBestX = X;                                  % each particle's own best
pBestF = F;
[gBestF, k] = min(pBestF);                   % best of the whole swarm
gBestX = pBestX(k, :);

curve = zeros(T, 1);

% --- Main loop ------------------------------------------------------------
for t = 1:T
    % inertia weight decreases linearly: exploration -> exploitation
    w = opts.wMax - (opts.wMax - opts.wMin) * (t - 1) / max(T - 1, 1);

    r1 = rand(nP, nVar);
    r2 = rand(nP, nVar);
    V = w * V ...
        + opts.c1 * r1 .* (pBestX - X) ...    % cognitive part (own memory)
        + opts.c2 * r2 .* (gBestX - X);       % social part (swarm memory)

    V = max(min(V, vMax), -vMax);            % velocity clamping
    X = X + V;

    % keep particles inside the bounds; stop them at the wall
    out = (X < lb) | (X > ub);
    X = max(min(X, ub), lb);
    V(out) = 0;

    % evaluate and update personal bests
    for i = 1:nP
        F(i) = fitnessFcn(X(i, :));
        if F(i) < pBestF(i)
            pBestF(i) = F(i);
            pBestX(i, :) = X(i, :);
        end
    end

    % update global best
    [bestNow, k] = min(pBestF);
    if bestNow < gBestF
        gBestF = bestNow;
        gBestX = pBestX(k, :);
    end

    curve(t) = gBestF;
end
end
