function F = spring_fitness(x)
%SPRING_FITNESS Single fitness value for the spring problem.
%   Constraint handling with a feasibility-first penalty:
%   - feasible design   -> F = spring weight
%   - infeasible design -> F = 100 + total constraint violation
%   The largest possible weight inside the bounds is (15+2)*1.3*2^2 = 88.4,
%   so any infeasible design is always worse than every feasible one, and
%   among infeasible designs the one with the smaller violation is better.

[f, g] = spring_design(x);

if any(~isfinite(g))
    F = Inf;                         % undefined design (division by zero)
    return;
end

violation = sum(max(0, g));          % only violated constraints count

if violation == 0
    F = f;
else
    F = 100 + violation;
end
end
