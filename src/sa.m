function [bestX, bestF, curve, info] = sa(fitnessFcn, lb, ub, opts, x0)
%SA Simulated Annealing (minimization), written from scratch.
%   [bestX, bestF, curve, info] = sa(fitnessFcn, lb, ub, opts)
%   [bestX, bestF, curve, info] = sa(fitnessFcn, lb, ub, opts, x0)
%
%   fitnessFcn : handle, takes a 1xnVar row vector, returns a scalar
%   lb, ub     : 1xnVar lower / upper bounds
%   opts       : struct with fields
%                T0      - starting temperature (T0 = 0 gives hill climbing)
%                alpha   - cooling factor, T <- alpha*T after each temperature
%                nTemps  - number of temperature levels (outer loop)
%                nMoves  - moves tried at each temperature (inner loop)
%                step0   - first step size, as a fraction of (ub - lb)
%                stepEnd - last step size, as a fraction of (ub - lb)
%   x0         : optional starting point (random inside the bounds if omitted)
%
%   curve(k)   : best fitness found after temperature level k
%   info       : T(k), acceptRate(k), currentF(k), path (every visited x)
%
%   Metropolis acceptance rule (Kirkpatrick et al. 1983):
%   dF = F(new) - F(current)
%   dF <= 0  -> always accept (better or equal)
%   dF >  0  -> accept with probability exp(-dF / T)

nVar   = numel(lb);
nTemps = opts.nTemps;
nMoves = opts.nMoves;

% --- Initialization -------------------------------------------------------
if nargin < 5 || isempty(x0)
    x = lb + rand(1, nVar) .* (ub - lb);    % random start inside bounds
else
    x = x0;
end
F = fitnessFcn(x);                          % current solution and its value

bestX = x;                                  % best solution seen so far
bestF = F;
T     = opts.T0;

curve           = zeros(nTemps, 1);
info.T          = zeros(nTemps, 1);
info.acceptRate = zeros(nTemps, 1);
info.currentF   = zeros(nTemps, 1);
info.path       = zeros(nTemps * nMoves + 1, nVar);
info.path(1, :) = x;
n = 1;                                      % row counter for info.path

% --- Main loop: one pass per temperature level ----------------------------
for k = 1:nTemps
    % step size shrinks geometrically: big jumps first, fine tuning last
    step  = opts.step0 * (opts.stepEnd / opts.step0) ^ ((k - 1) / max(nTemps - 1, 1));
    sigma = step * (ub - lb);

    nAccepted = 0;
    for m = 1:nMoves
        % neighbour: small random (Gaussian) change of the current solution
        xNew = x + sigma .* randn(1, nVar);
        xNew = max(min(xNew, ub), lb);      % keep it inside the bounds
        FNew = fitnessFcn(xNew);

        dF = FNew - F;
        if dF <= 0 || rand < exp(-dF / T)   % Metropolis rule
            x = xNew;
            F = FNew;
            nAccepted = nAccepted + 1;
            if F < bestF                    % remember the best ever seen
                bestX = x;
                bestF = F;
            end
        end

        n = n + 1;
        info.path(n, :) = x;
    end

    curve(k)           = bestF;
    info.T(k)          = T;
    info.acceptRate(k) = nAccepted / nMoves;
    info.currentF(k)   = F;

    T = opts.alpha * T;                     % cooling schedule (geometric)
end
end
