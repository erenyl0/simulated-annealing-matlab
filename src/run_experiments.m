%% Simulated Annealing: all experiments of the final presentation
% Part A: main problem - global minimum of the 2-D Rastrigin landscape
% Part B: comparison benchmark - spring design (same problem as the midterm),
%         SA vs hill climbing vs PSO with the same evaluation budget
% Part C: parameter study (starting temperature T0, cooling factor alpha)
% Run with F5 while MATLAB's current folder is this "src" folder.
clc; clear; close all;

projectDir = fileparts(mfilename('fullpath'));
figDir     = fullfile(projectDir, '..', 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% Figure style (one colour per method, used in every figure)
cSA   = [0.145 0.490 0.878];   % blue   #257de0  simulated annealing
cPSO  = [0.957 0.447 0.188];   % orange #f47230  PSO (midterm)
cHC   = [0.000 0.722 0.580];   % aqua   #00b894  hill climbing (SA with T0 = 0)
cInk  = [0.10 0.10 0.10];      % main text
cInk2 = [0.40 0.40 0.40];      % secondary text, reference lines
cGrid = [0.85 0.85 0.85];      % contour lines
blues = [0.518 0.725 0.953;    % light -> dark blue, for ordered values
         0.145 0.490 0.878;
         0.055 0.239 0.494];
set(groot, 'defaultAxesFontName', 'Segoe UI', 'defaultTextFontName', 'Segoe UI', ...
    'defaultAxesFontSize', 11, 'defaultAxesXColor', cInk2, 'defaultAxesYColor', cInk2, ...
    'defaultAxesGridColor', cGrid, 'defaultAxesGridAlpha', 1, 'defaultAxesBox', 'off');

%% ========================================================================
%  PART A - Rastrigin demo
%  =========================================================================
ras   = @(x) 20 + sum(x.^2 - 10*cos(2*pi*x));   % global minimum f = 0 at (0,0)
lbR   = [-5.12 -5.12];
ubR   = [ 5.12  5.12];
x0R   = [4 4];                                  % start inside a local minimum

optsR.nTemps  = 200;
optsR.nMoves  = 50;                             % 200*50 = 10,000 moves
optsR.step0   = 0.03;                           % small, local steps (sigma ~ 0.3),
optsR.stepEnd = 0.03;                           % kept constant so that T is the ONLY
                                                % difference between HC and SA here
optsR.alpha   = 0.974;                          % T falls from 20 to ~0.1 in 200 levels
optsR.T0      = 20;                             % a +10 worse move: p = exp(-0.5) = 0.61
optsHC        = optsR;
optsHC.T0     = 0;                              % T = 0 -> hill climbing

%% A1) One run of each from the same start (figure)
demoSeed = 1;
rng(demoSeed); [xHC, fHC, ~, infoHC] = sa(ras, lbR, ubR, optsHC, x0R);
rng(demoSeed); [xSA, fSA, ~, infoSA] = sa(ras, lbR, ubR, optsR,  x0R);
fprintf('Rastrigin demo (seed %d, start [%g %g], f = %.2f)\n', demoSeed, x0R, ras(x0R));
fprintf('  hill climbing : x = [%7.4f %7.4f]  f = %.4f\n', xHC, fHC);
fprintf('  SA            : x = [%7.4f %7.4f]  f = %.4f\n\n', xSA, fSA);

[gx, gy] = meshgrid(linspace(-5.12, 5.12, 400));
gz = 20 + gx.^2 - 10*cos(2*pi*gx) + gy.^2 - 10*cos(2*pi*gy);

figA = figure('Theme', 'light', 'Position', [100 100 1100 520]);
tl = tiledlayout(figA, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
paths  = {infoHC.path, infoSA.path};
bests  = {xHC, xSA};
finals = [fHC fSA];
names  = {'Hill climbing (T = 0)', 'Simulated annealing (T_0 = 20)'};
cols   = {cHC, cSA};
for p = 1:2
    ax = nexttile(tl);
    contour(ax, gx, gy, gz, 12, 'LineColor', cGrid); hold(ax, 'on');
    P = paths{p};
    plot(ax, P(:,1), P(:,2), '-', 'Color', [cols{p} 0.55], 'LineWidth', 1);
    plot(ax, 0, 0, 'p', 'MarkerSize', 16, 'MarkerFaceColor', cInk, 'MarkerEdgeColor', 'w');
    plot(ax, P(1,1), P(1,2), 'o', 'MarkerSize', 9, 'MarkerFaceColor', 'w', ...
         'MarkerEdgeColor', cInk, 'LineWidth', 1.5);
    plot(ax, bests{p}(1), bests{p}(2), 'o', 'MarkerSize', 10, 'MarkerFaceColor', cols{p}, ...
         'MarkerEdgeColor', 'w', 'LineWidth', 1.5);
    text(ax, P(1,1) + 0.25, P(1,2) + 0.35, 'start', 'Color', cInk, 'FontSize', 11);
    text(ax, 0.3, -0.45, 'global minimum', 'Color', cInk, 'FontSize', 11);
    text(ax, bests{p}(1) + 0.25, bests{p}(2) + 0.35, 'best found', 'Color', cInk, 'FontSize', 11);
    axis(ax, 'equal'); xlim(ax, [-5.12 5.12]); ylim(ax, [-5.12 5.12]);
    xlabel(ax, 'x_1'); ylabel(ax, 'x_2');
    title(ax, sprintf('%s:  best f = %.3f', names{p}, finals(p)), ...
          'Color', cInk, 'FontWeight', 'normal');
end
exportgraphics(figA, fullfile(figDir, 'fig1_rastrigin_paths.png'), 'Resolution', 200);

%% A2) What happens inside one SA run (figure)
nEvalA   = size(infoSA.path, 1);
fCurrent = zeros(nEvalA, 1);
for i = 1:nEvalA
    fCurrent(i) = ras(infoSA.path(i, :));
end
fBestSoFar = cummin(fCurrent);
levelEnd   = (1:optsR.nTemps)' * optsR.nMoves + 1;   % move index at end of each level

figB = figure('Theme', 'light', 'Position', [100 100 1100 640]);
tl = tiledlayout(figB, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(tl);
semilogy(ax1, 1:nEvalA, fCurrent + 1e-6, '-', 'Color', [cSA 0.35], 'LineWidth', 0.75); hold(ax1, 'on');
semilogy(ax1, 1:nEvalA, fBestSoFar + 1e-6, '-', 'Color', cInk, 'LineWidth', 2);
ylabel(ax1, 'f'); grid(ax1, 'on'); ax1.YMinorGrid = 'off'; ax1.XTickLabel = {};
legend(ax1, {'current solution', 'best so far'}, 'Location', 'northeast', 'Box', 'off');
title(ax1, 'One SA run on the Rastrigin function', 'Color', cInk, 'FontWeight', 'normal');
ax2 = nexttile(tl);
semilogy(ax2, levelEnd, infoSA.T, '-', 'Color', cSA, 'LineWidth', 2);
ylabel(ax2, 'temperature T'); grid(ax2, 'on'); ax2.YMinorGrid = 'off'; ax2.XTickLabel = {};
ax3 = nexttile(tl);
plot(ax3, levelEnd, infoSA.acceptRate, '-', 'Color', cSA, 'LineWidth', 2);
ylabel(ax3, 'accepted moves'); ylim(ax3, [0 1]); grid(ax3, 'on');
ax3.YTickLabel = compose('%d%%', round(ax3.YTick * 100));
xlabel(ax3, 'move number');
linkaxes([ax1 ax2 ax3], 'x'); xlim(ax3, [1 nEvalA]);
exportgraphics(figB, fullfile(figDir, 'fig2_sa_inside_one_run.png'), 'Resolution', 200);

%% A3) 30 runs from the same start and from random starts (table)
nRuns = 30;
resR  = zeros(nRuns, 4);      % [HC fixed, SA fixed, HC random, SA random]
for r = 1:nRuns
    rng(r); [~, resR(r,1)] = sa(ras, lbR, ubR, optsHC, x0R);
    rng(r); [~, resR(r,2)] = sa(ras, lbR, ubR, optsR,  x0R);
    rng(r); [~, resR(r,3)] = sa(ras, lbR, ubR, optsHC);
    rng(r); [~, resR(r,4)] = sa(ras, lbR, ubR, optsR);
end
TR = table(mean(resR)', median(resR)', sum(resR < 0.5)', ...
    'VariableNames', {'MeanF', 'MedianF', 'ReachedGlobalMin'}, ...
    'RowNames', {'HillClimbing_start44', 'SA_start44', 'HillClimbing_randomStart', 'SA_randomStart'});
fprintf('Rastrigin, %d runs each (global minimum reached = final f < 0.5)\n', nRuns);
disp(TR);
writetable(TR, fullfile(projectDir, 'results_rastrigin.csv'), 'WriteRowNames', true);

%% A4) Metropolis acceptance probability (concept figure)
dF   = linspace(0, 10, 300);
Tset = [1 3 10];
figC = figure('Theme', 'light', 'Position', [100 100 800 460]);
ax = axes(figC); hold(ax, 'on');
for j = 1:numel(Tset)
    plot(ax, dF, exp(-dF / Tset(j)), '-', 'Color', blues(j, :), 'LineWidth', 2.5);
end
labelX = [1.2 3.5 6.5];
for j = 1:numel(Tset)
    text(ax, labelX(j), exp(-labelX(j) / Tset(j)) + 0.06, sprintf('T = %g', Tset(j)), ...
         'Color', cInk, 'FontSize', 12);
end
xlabel(ax, '\DeltaF  (how much worse the new solution is)');
ylabel(ax, 'probability of accepting it');
title(ax, 'Acceptance probability p = exp(-\DeltaF / T)', ...
      'Color', cInk, 'FontWeight', 'normal');
legend(ax, compose('T = %g', Tset), 'Location', 'northeast', 'Box', 'off');
grid(ax, 'on'); ylim(ax, [0 1.05]);
exportgraphics(figC, fullfile(figDir, 'fig3_acceptance_probability.png'), 'Resolution', 200);

%% ========================================================================
%  PART B - Spring design: SA vs hill climbing vs PSO
%  =========================================================================
lb = [0.05 0.25  2];                 % [d D N] lower bounds
ub = [2.00 1.30 15];                 % [d D N] upper bounds
fitnessFcn = @spring_fitness;
fLit = 0.012665;                     % best known value in literature
xLit = [0.051689 0.356718 11.288966];

optsSA.nTemps  = 150;
optsSA.nMoves  = 100;                % 1 + 150*100 = 15,001 evaluations
optsSA.step0   = 0.2;
optsSA.stepEnd = 1e-5;
optsSA.T0      = 3e-3;               % a 0.001 worse design: p = exp(-1/3) = 0.72
optsSA.alpha   = 0.94;               % T falls from 3e-3 to ~3e-7
optsSHC        = optsSA;
optsSHC.T0     = 0;                  % hill climbing, same steps and budget

optsPSO.nParticles = 30;             % exactly the midterm settings
optsPSO.maxIter    = 500;            % 30*(500+1) = 15,030 evaluations
optsPSO.wMax       = 0.9;
optsPSO.wMin       = 0.4;
optsPSO.c1         = 2.0;
optsPSO.c2         = 2.0;
optsPSO.vMaxRatio  = 0.2;

evalsSA  = 1 + optsSA.nMoves * (1:optsSA.nTemps);
evalsPSO = optsPSO.nParticles * ((1:optsPSO.maxIter) + 1);
fprintf('Evaluation budget: SA %d, PSO %d\n\n', evalsSA(end), evalsPSO(end));

%% B1) Check the model with the literature design
[fCheck, gCheck] = spring_design(xLit);
fprintf('Literature design  d=%.6f D=%.6f N=%.6f\n', xLit);
fprintf('  f = %.6f   g = [%s]\n\n', fCheck, sprintf('%.2e ', gCheck));

%% B2) 30 independent runs of each method
saF  = zeros(nRuns, 1);  saX  = zeros(nRuns, 3);  saCurves  = zeros(optsSA.nTemps, nRuns);
hcF  = zeros(nRuns, 1);  hcX  = zeros(nRuns, 3);  hcCurves  = zeros(optsSA.nTemps, nRuns);
psoF = zeros(nRuns, 1);  psoX = zeros(nRuns, 3);  psoCurves = zeros(optsPSO.maxIter, nRuns);
saTime = zeros(nRuns, 1);  psoTime = zeros(nRuns, 1);

for r = 1:nRuns
    rng(r); tic;                                   % SA and HC share the start point
    [saX(r,:), saF(r), saCurves(:,r)] = sa(fitnessFcn, lb, ub, optsSA);
    saTime(r) = toc;
    rng(r);
    [hcX(r,:), hcF(r), hcCurves(:,r)] = sa(fitnessFcn, lb, ub, optsSHC);
    rng(r); tic;                                   % same seeds as the midterm
    [psoX(r,:), psoF(r), psoCurves(:,r)] = pso(fitnessFcn, lb, ub, optsPSO);
    psoTime(r) = toc;
end

stats = @(v) [min(v) max(v) mean(v) median(v) std(v)];
T1 = array2table([stats(hcF); stats(saF); stats(psoF)], ...
    'VariableNames', {'Best', 'Worst', 'Mean', 'Median', 'Std'}, ...
    'RowNames', {'HillClimbing', 'SA', 'PSO'});
T1.FeasibleRuns = [sum(hcF < 100); sum(saF < 100); sum(psoF < 100)];
T1.Within1pct   = [sum(hcF <= 1.01*fLit); sum(saF <= 1.01*fLit); sum(psoF <= 1.01*fLit)];
T1.MeanTime_s   = [NaN; mean(saTime); mean(psoTime)];
fprintf('Spring design, %d independent runs (~15,000 evaluations each)\n', nRuns);
disp(T1);
fprintf('Runs that ended far away (f > 0.015): HC %d, SA %d, PSO %d\n\n', ...
        sum(hcF > 0.015), sum(saF > 0.015), sum(psoF > 0.015));
writetable(T1, fullfile(projectDir, 'results_sa_vs_pso.csv'), 'WriteRowNames', true);

[~, kBest] = min(saF);
xBest = saX(kBest, :);
[fBest, gBest] = spring_design(xBest);
fprintf('Best SA design (run %d)\n', kBest);
fprintf('  d = %.6f   D = %.6f   N = %.6f\n', xBest);
fprintf('  f = %.6f   g = [%s]\n', fBest, sprintf('%.2e ', gBest));
fprintf('  difference to literature: %.4f %%\n\n', 100 * (fBest - fLit) / fLit);

%% B3) Convergence figure (median of 30 runs)
figD = figure('Theme', 'light', 'Position', [100 100 900 480]);
ax = axes(figD);
plot(ax, evalsSA,  median(hcCurves, 2),  '-', 'Color', cHC,  'LineWidth', 2); hold(ax, 'on');
plot(ax, evalsSA,  median(saCurves, 2),  '-', 'Color', cSA,  'LineWidth', 2);
plot(ax, evalsPSO, median(psoCurves, 2), '-', 'Color', cPSO, 'LineWidth', 2);
yline(ax, fLit, '--', 'literature 0.012665', 'Color', cInk2, 'LineWidth', 1, ...
      'LabelHorizontalAlignment', 'center', 'LabelVerticalAlignment', 'bottom', 'FontSize', 10);
xlabel(ax, 'number of function evaluations');
ylabel(ax, 'best spring weight (median of 30 runs)');
title(ax, 'Convergence on the spring problem', 'Color', cInk, 'FontWeight', 'normal');
legend(ax, {'Hill climbing', 'Simulated annealing', 'PSO'}, 'Location', 'northeast', 'Box', 'off');
grid(ax, 'on'); ylim(ax, [0.012 0.03]); xlim(ax, [0 15100]);
exportgraphics(figD, fullfile(figDir, 'fig4_spring_convergence.png'), 'Resolution', 200);

%% B4) Distribution of final results
figE = figure('Theme', 'light', 'Position', [100 100 900 480]);
ax = axes(figE); hold(ax, 'on');
methods = {'Hill climbing', 'Simulated annealing', 'PSO'};
vals    = {hcF, saF, psoF};
cols    = {cHC, cSA, cPSO};
for m = 1:3
    boxchart(ax, categorical(repmat(methods(m), nRuns, 1), methods), vals{m}, ...
             'BoxFaceColor', cols{m}, 'MarkerColor', cols{m}, 'WhiskerLineColor', cols{m}, ...
             'BoxWidth', 0.45);
end
yline(ax, fLit, '--', 'literature', 'Color', cInk2, 'LineWidth', 1, 'FontSize', 10);
ylabel(ax, 'final spring weight f');
title(ax, sprintf('Final results of %d independent runs', nRuns), 'Color', cInk, 'FontWeight', 'normal');
grid(ax, 'on'); ylim(ax, [0.0125 0.018]);
exportgraphics(figE, fullfile(figDir, 'fig5_spring_boxplot.png'), 'Resolution', 200);

%% ========================================================================
%  PART C - Parameter study on the spring problem
%  =========================================================================
%% C1) Starting temperature T0 (alpha and budget fixed)
T0set   = [0 1e-4 1e-3 3e-3 1e-2 1e-1 1];
T0names = {'0 (HC)', '1e-4', '1e-3', '3e-3', '1e-2', '1e-1', '1'};
resT0   = zeros(nRuns, numel(T0set));
for s = 1:numel(T0set)
    o = optsSA;  o.T0 = T0set(s);
    for r = 1:nRuns
        rng(r); [~, resT0(r, s)] = sa(fitnessFcn, lb, ub, o);
    end
end
T2 = table(T0set', mean(resT0)', median(resT0)', std(resT0)', min(resT0)', ...
    'VariableNames', {'T0', 'Mean', 'Median', 'Std', 'Best'});
disp('Effect of starting temperature T0');
disp(T2);
writetable(T2, fullfile(projectDir, 'results_T0.csv'));

%% C2) Cooling factor alpha (T0 and budget fixed)
alphaSet = [0.90 0.94 0.97 0.99];
resA     = zeros(nRuns, numel(alphaSet));
for s = 1:numel(alphaSet)
    o = optsSA;  o.alpha = alphaSet(s);
    for r = 1:nRuns
        rng(r); [~, resA(r, s)] = sa(fitnessFcn, lb, ub, o);
    end
end
T3 = table(alphaSet', optsSA.T0 * alphaSet'.^(optsSA.nTemps - 1), mean(resA)', ...
    median(resA)', std(resA)', min(resA)', ...
    'VariableNames', {'alpha', 'FinalT', 'Mean', 'Median', 'Std', 'Best'});
disp('Effect of cooling factor alpha');
disp(T3);
writetable(T3, fullfile(projectDir, 'results_alpha.csv'));

figF = figure('Theme', 'light', 'Position', [100 100 1100 460]);
tl = tiledlayout(figF, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
catT0 = categorical(repmat(T0names, nRuns, 1), T0names);
boxchart(ax, catT0(:), resT0(:), 'BoxFaceColor', cSA, 'MarkerColor', cSA, ...
         'WhiskerLineColor', cSA, 'BoxWidth', 0.5);
yline(ax, fLit, '--', 'Color', cInk2, 'LineWidth', 1);
ylabel(ax, 'final spring weight f'); xlabel(ax, 'starting temperature T_0');
title(ax, 'Effect of T_0  (\alpha = 0.94)', 'Color', cInk, 'FontWeight', 'normal');
grid(ax, 'on'); ylim(ax, [0.0125 0.032]);
ax = nexttile(tl); hold(ax, 'on');
aNames = compose('%.2f', alphaSet);
catA = categorical(repmat(aNames, nRuns, 1), aNames);
boxchart(ax, catA(:), resA(:), 'BoxFaceColor', cSA, 'MarkerColor', cSA, ...
         'WhiskerLineColor', cSA, 'BoxWidth', 0.5);
yline(ax, fLit, '--', 'Color', cInk2, 'LineWidth', 1);
xlabel(ax, 'cooling factor \alpha');
title(ax, 'Effect of \alpha  (T_0 = 3e-3)', 'Color', cInk, 'FontWeight', 'normal');
grid(ax, 'on'); ylim(ax, [0.0125 0.019]);
exportgraphics(figF, fullfile(figDir, 'fig6_parameters.png'), 'Resolution', 200);

%% Save everything
save(fullfile(projectDir, 'results.mat'), 'optsR', 'optsSA', 'optsPSO', 'lb', 'ub', ...
     'resR', 'TR', 'saF', 'saX', 'hcF', 'hcX', 'psoF', 'psoX', 'saCurves', 'hcCurves', ...
     'psoCurves', 'T1', 'T2', 'T3', 'resT0', 'resA', 'xBest', 'fBest', 'gBest');
fprintf('Done. Figures saved to %s\n', figDir);
