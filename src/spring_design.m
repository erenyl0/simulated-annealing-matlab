function [f, g] = spring_design(x)
%SPRING_DESIGN Tension/compression spring design problem.
%   [f, g] = spring_design(x) returns the spring weight f and the
%   constraint values g for the design x = [d, D, N]:
%       d : wire diameter            (0.05 <= d <= 2)
%       D : mean coil diameter       (0.25 <= D <= 1.3)
%       N : number of active coils   (2    <= N <= 15)
%   A design is feasible when all(g <= 0).

d = x(1);
D = x(2);
N = x(3);

% Objective: weight of the spring
f = (N + 2) * D * d^2;

% Constraints (g <= 0 means satisfied)
g = zeros(1, 4);
g(1) = 1 - (D^3 * N) / (71785 * d^4);                                   % minimum deflection
g(2) = (4*D^2 - d*D) / (12566 * (D*d^3 - d^4)) + 1 / (5108 * d^2) - 1;  % shear stress
g(3) = 1 - (140.45 * d) / (D^2 * N);                                    % surge frequency
g(4) = (D + d) / 1.5 - 1;                                               % outer diameter limit
end
