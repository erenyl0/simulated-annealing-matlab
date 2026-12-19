%% Concept figure for the presentation: why greedy search gets stuck
% A 1-D function with one global minimum and several local minima.
% No optimisation is run here; the figure only explains the idea.
clc; clear; close all;

projectDir = fileparts(mfilename('fullpath'));
figDir     = fullfile(projectDir, '..', 'figures');

cSA  = [0.145 0.490 0.878];   % blue  - simulated annealing
cHC  = [0.000 0.722 0.580];   % aqua  - hill climbing
cInk = [0.10 0.10 0.10];
set(groot, 'defaultAxesFontName', 'Segoe UI', 'defaultTextFontName', 'Segoe UI');

f = @(x) 0.1*x.^2 - cos(2*x);           % global minimum at x = 0
x = linspace(-6, 6, 600);

% positions of the local minimum and of the hill top, read from the grid
% (only used to place the markers on the curve)
right  = x(x > 2 & x < 4);    [~, i] = min(f(right));  xLocal = right(i);
middle = x(x > 0.5 & x < 2.5); [~, j] = max(f(middle)); xHill  = middle(j);

fig = figure('Theme', 'light', 'Position', [100 100 1000 430]);
ax = axes(fig); hold(ax, 'on');
plot(ax, x, f(x), '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 2);

% hill climbing: stuck in the local minimum
plot(ax, xLocal, f(xLocal), 'o', 'MarkerSize', 14, 'MarkerFaceColor', cHC, ...
     'MarkerEdgeColor', 'w', 'LineWidth', 1.5);
text(ax, xLocal + 0.35, f(xLocal) - 0.12, {'hill climbing stops here', '(every neighbour is worse)'}, ...
     'Color', cInk, 'FontSize', 12);

% simulated annealing: goes uphill over the barrier
xs = linspace(xLocal, 0, 60);
arc = f(xs) + 0.9 * sin(pi * (xs - xLocal) / (0 - xLocal));
plot(ax, xs, arc, ':', 'Color', cSA, 'LineWidth', 2.5);
plot(ax, 0, f(0), 'o', 'MarkerSize', 14, 'MarkerFaceColor', cSA, ...
     'MarkerEdgeColor', 'w', 'LineWidth', 1.5);
text(ax, xHill - 0.2, f(xHill) + 1.6, {'SA sometimes accepts', 'an uphill (worse) move'}, ...
     'Color', cInk, 'FontSize', 12, 'HorizontalAlignment', 'center');
text(ax, 0, f(0) - 0.22, 'global minimum', 'Color', cInk, 'FontSize', 12, ...
     'HorizontalAlignment', 'center');

xlabel(ax, 'solution x'); ylabel(ax, 'objective f(x)');
ax.XColor = [0.4 0.4 0.4]; ax.YColor = [0.4 0.4 0.4]; ax.Box = 'off';
ax.XTick = []; ax.YTick = [];
xlim(ax, [-6 6]); ylim(ax, [-1.5 4.2]);
exportgraphics(fig, fullfile(figDir, 'fig0_local_minimum.png'), 'Resolution', 200);
