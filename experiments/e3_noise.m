% E3: estimator sensitivity to measurement noise (Monte Carlo).
% Noise of several types and levels is added to ode45 positions (nominal parameters from E2).
% Each (type, level) pair is estimated R times; bias, std and relative RMSE are averaged.

fig_style;
d = pi/180;
t = (0:0.01:5)';                       % fs = 100 Hz, 5 s (as in E2)
p = [0.95, 18*d, 30*d, 36, 32, 0];     % nominal parameters
T = 1/p(1);
X0 = synthetic_positions(p, t);        % noise-free data

types = {'gauss', 'uniform', 'ar1', 'outliers'};
typeLabels = {'gaussowski', 'jednostajny', 'skorelowany AR(1)', 'z obserwacjami odstającymi'};
sigmas = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5];   % noise std [cm]
R = 500;                                               % repetitions per (type, level)
sigmaRef = 1;                                          % level for the box plot and example
sigmaTab = [0.1, 0.5, 2];                              % levels for the mean +- std table

names = {'$f$', '$\alpha_\mathrm{max}$', '$\beta_\mathrm{max}$', ...
    '$l_\mathrm{f}$', '$l_\mathrm{t}$', '$\tau$'};
nT = numel(types); nS = numel(sigmas); nP = numel(names);

%% Computation (cached, it is thousands of lsqnonlin fits)
cfg = struct('p', p, 't', t, 'types', {types}, 'sigmas', sigmas, 'R', R);
cacheDir = fullfile(fileparts(fileparts(which('estimate_params'))), 'results', 'cache');
cacheFile = fullfile(cacheDir, 'e3.mat');
useCache = isfile(cacheFile);
if useCache
    S = load(cacheFile);
    useCache = isequal(S.cfg, cfg);
end

if useCache
    EA = S.EA; EB = S.EB; flags = S.flags; rmseK = S.rmseK; rmseA = S.rmseA;
    fprintf('E3: results loaded from %s\n', cacheFile);
else
    % EA, EB: signed relative errors (stages A and B), size [type, level, repetition, parameter]
    % tau error is circular, relative to T
    EA = zeros(nT, nS, R, nP); EB = EA;
    flags = zeros(nT, nS, R);
    rmseK = zeros(nT, nS, R); rmseA = rmseK;   % model RMSE against noise-free data [cm]
    tic;
    for i = 1:nT
        for j = 1:nS
            for r = 1:R
                % common random numbers: repetition r uses the same base draw at every level
                rng(r);
                Xn = add_noise(X0, types{i}, sigmas(j));
                [pB, pA, flags(i, j, r)] = estimate_params(t, Xn);
                EA(i, j, r, :) = rel_err(pA, p);
                EB(i, j, r, :) = rel_err(pB, p);
                q = fit_quality(X0, gait_positions(pB, t));
                rmseK(i, j, r) = q.rmseKnee;
                rmseA(i, j, r) = q.rmseAnkle;
            end
        end
        fprintf('E3: %-10s noise done (%.0f s)\n', types{i}, toc);
    end
    if ~isfolder(cacheDir), mkdir(cacheDir); end
    save(cacheFile, 'cfg', 'EA', 'EB', 'flags', 'rmseK', 'rmseA');
end

%% Statistics over repetitions
rmsA = squeeze(sqrt(mean(EA.^2, 3)));   % [type, level, parameter]
rmsB = squeeze(sqrt(mean(EB.^2, 3)));
biasA = squeeze(mean(EA, 3));
biasB = squeeze(mean(EB, 3));
stdA = squeeze(std(EA, 0, 3));
stdB = squeeze(std(EB, 0, 3));
jRef = find(sigmas == sigmaRef, 1);

fprintf('E3: failed fits (exitflag <= 0): %d of %d\n', sum(flags(:) <= 0), numel(flags));
for i = 1:nT
    fprintf('Noise %s (relative RMSE, bias, std):\n', types{i});
    for j = 1:nS
        fprintf('  sigma = %4.2f cm  failed %d\n', sigmas(j), sum(flags(i, j, :) <= 0));
        fprintf('    A rmse %s| bias %s| std %s\n', sprintf('%.2e ', rmsA(i, j, :)), ...
            sprintf('%+.1e ', biasA(i, j, :)), sprintf('%.1e ', stdA(i, j, :)));
        fprintf('    B rmse %s| bias %s| std %s\n', sprintf('%.2e ', rmsB(i, j, :)), ...
            sprintf('%+.1e ', biasB(i, j, :)), sprintf('%.1e ', stdB(i, j, :)));
    end
    % log-log slope of error vs sigma, about 1 means error proportional to noise
    slopeA = arrayfun(@(k) polyfit(log(sigmas), log(rmsA(i, :, k)), 1) * [1; 0], 1:nP);
    slopeB = arrayfun(@(k) polyfit(log(sigmas), log(rmsB(i, :, k)), 1) * [1; 0], 1:nP);
    fprintf('  log-log slope A: %s\n', sprintf('%.2f ', slopeA));
    fprintf('  log-log slope B: %s\n', sprintf('%.2f ', slopeB));
end

% Stage A length bias vs expected sigma^2/(2l) for l_f (knee only noisy)
% and sigma^2/l_t for l_t (both ends noisy), Gaussian noise
fprintf('Stage A length bias [cm] (gauss), measured vs expected:\n');
for j = 1:nS
    fprintf('  sigma = %4.2f  l_f %+.2e (%.2e)  l_t %+.2e (%.2e)\n', sigmas(j), ...
        biasA(1, j, 4)*p(4), sigmas(j)^2/(2*p(4)), biasA(1, j, 5)*p(5), sigmas(j)^2/p(5));
end

%% Figure 1: relative RMSE of parameters vs noise level
colors = lines(nT);
fig = figure('Units', 'centimeters', 'Position', [2 2 18 12]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
for k = 1:nP
    nexttile; hold on;
    h = gobjects(nT + 1, 1);
    for i = 1:nT
        h(i) = plot(sigmas, rmsB(i, :, k), '-o', 'Color', colors(i, :), ...
            'MarkerFaceColor', colors(i, :), 'MarkerSize', 3);
    end
    h(end) = plot(sigmas, rmsA(1, :, k), 'k--');   % stage A, Gaussian noise
    set(gca, 'XScale', 'log', 'YScale', 'log');
    title(names{k});
end
xlabel(tl, '$\sigma$ [cm]', 'Interpreter', 'latex');
ylabel(tl, 'błąd względny (RMS z powtórzeń)', 'Interpreter', 'tex');
lg = legend(h, [cellfun(@(s) ['etap B, ' s], typeLabels, 'UniformOutput', false), {'etap A, gaussowski'}], ...
    'Interpreter', 'tex', 'Orientation', 'horizontal', 'NumColumns', 3);
lg.Layout.Tile = 'north';
save_fig(fig, 'e3_errors');

%% Figure 2: stage B error distribution per noise type at sigma = sigmaRef
fig = figure('Units', 'centimeters', 'Position', [2 2 18 9]);
xs = []; ys = []; gs = [];
for i = 1:nT
    for k = 1:nP
        e = abs(squeeze(EB(i, jRef, :, k)));
        xs = [xs; k*ones(R, 1)]; ys = [ys; e]; gs = [gs; i*ones(R, 1)]; %#ok<AGROW>
    end
end
b = boxchart(xs, ys, 'GroupByColor', categorical(gs, 1:nT, typeLabels), 'MarkerSize', 3);
for i = 1:nT, b(i).BoxFaceColor = colors(i, :); b(i).MarkerColor = colors(i, :); end
set(gca, 'YScale', 'log', 'XTick', 1:nP, 'XTickLabel', names);
ylabel('|błąd względny| etapu B', 'Interpreter', 'tex');
title(sprintf('$\\sigma = %g$ cm, %d powt\\''orze\\''n', sigmaRef, R));
legend('Interpreter', 'tex', 'Location', 'northoutside', 'Orientation', 'horizontal');
save_fig(fig, 'e3_box');

%% Figure 3: trajectory reconstruction accuracy (model vs noise-free data)
fig = figure('Units', 'centimeters', 'Position', [2 2 16 8]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
rm = {mean(rmseK, 3), mean(rmseA, 3)};
ttl = {'kolano', 'kostka'};
for c = 1:2
    nexttile; hold on;
    h = gobjects(nT + 1, 1);
    for i = 1:nT
        h(i) = plot(sigmas, rm{c}(i, :), '-o', 'Color', colors(i, :), ...
            'MarkerFaceColor', colors(i, :), 'MarkerSize', 3);
    end
    % reference: error of the noisy data itself (two coordinates)
    h(end) = plot(sigmas, sqrt(2)*sigmas, 'k:');
    set(gca, 'XScale', 'log', 'YScale', 'log');
    title(ttl{c}, 'Interpreter', 'tex', 'FontWeight', 'normal');
end
xlabel(tl, '$\sigma$ [cm]', 'Interpreter', 'latex');
ylabel(tl, 'RMSE wzgl. trajektorii prawdziwej [cm]', 'Interpreter', 'tex', 'FontSize', 9);
lg = legend(h, [typeLabels, {'dane zaszumione (\surd2\sigma)'}], 'Interpreter', 'tex', ...
    'Orientation', 'horizontal', 'NumColumns', 3);
lg.Layout.Tile = 'north';
save_fig(fig, 'e3_rmse');

%% Figure 4: example fit, Gaussian noise, sigma = sigmaRef
rng(1);
Xn = add_noise(X0, 'gauss', sigmaRef);
pB = estimate_params(t, Xn);
Xh = gait_positions(pB, t);
fig = figure('Units', 'centimeters', 'Position', [2 2 12 12]);
hold on; axis equal;
h = gobjects(4, 1);
h(1) = plot(Xn(:, 1), Xn(:, 2), '.', 'Color', [0.7 0.7 1], 'MarkerSize', 4);
plot(Xn(:, 3), Xn(:, 4), '.', 'Color', [1 0.7 0.7], 'MarkerSize', 4);
h(2) = plot(X0(:, 1), X0(:, 2), 'k-', 'LineWidth', 2);
plot(X0(:, 3), X0(:, 4), 'k-', 'LineWidth', 2);
h(3) = plot(Xh(:, 1), Xh(:, 2), 'b--');
h(4) = plot(Xh(:, 3), Xh(:, 4), 'r--');
plot(0, 0, 'ks', 'MarkerFaceColor', 'k');
axis padded;
xlabel('$x$ [cm]'); ylabel('$y$ [cm]');
title(sprintf('szum gaussowski, $\\sigma = %g$ cm', sigmaRef));
legend(h, {'dane zaszumione', 'trajektoria prawdziwa', 'model (kolano)', 'model (kostka)'}, ...
    'Interpreter', 'tex', 'Location', 'southoutside', 'NumColumns', 2);
save_fig(fig, 'e3_example');

%% Tables
% relative RMSE of stage B vs sigma, Gaussian noise
header = [{'$\sigma$ [cm]'}, names];
rows = cell(nS, nP + 1);
for j = 1:nS
    rows(j, :) = [{sprintf('%g', sigmas(j))}, arrayfun(@(k) sci(rmsB(1, j, k)), 1:nP, 'UniformOutput', false)];
end
latex_table('e3_gauss', header, rows, repmat('c', 1, nP + 1));

% relative RMSE of stage B per noise type at sigma = sigmaRef
rows = cell(nT, nP + 2);
for i = 1:nT
    rows(i, :) = [typeLabels(i), arrayfun(@(k) sci(rmsB(i, jRef, k)), 1:nP, 'UniformOutput', false), ...
        {sprintf('%d', sum(flags(i, jRef, :) <= 0))}];
end
latex_table('e3_types', [{'szum'}, names, {'nieudane'}], rows, ['l' repmat('c', 1, nP + 1)]);

% mean +- std of stage A and B estimates (display units), Gaussian noise
scale = [1, 1/d, 1/d, 1, 1, 1];
unitNames = {'$f$ [Hz]', '$\alpha_\mathrm{max}$ [$^\circ$]', '$\beta_\mathrm{max}$ [$^\circ$]', ...
    '$l_\mathrm{f}$ [cm]', '$l_\mathrm{t}$ [cm]', '$\tau$ [s]'};
rows = cell(2*numel(sigmaTab), nP + 2);
for m = 1:numel(sigmaTab)
    j = find(sigmas == sigmaTab(m), 1);
    stages = {EA, EB};
    for s = 1:2
        Q = estimates(squeeze(stages{s}(1, j, :, :)), p).*scale;
        cells = arrayfun(@(k) sprintf('\\num{%.4f} $\\pm$ \\num{%.1e}', mean(Q(:, k)), std(Q(:, k))), ...
            1:nP, 'UniformOutput', false);
        rows(2*(m - 1) + s, :) = [{sprintf('%g', sigmaTab(m)), char('A' + s - 1)}, cells];
    end
end
latex_table('e3_estimates', [{'$\sigma$ [cm]', 'etap'}, unitNames], rows, ['cc' repmat('c', 1, nP)]);

function e = rel_err(q, p)
% Signed relative error, tau error circular and relative to the true period.
T = 1/p(1);
e = [(q(1:5) - p(1:5))./p(1:5), (mod(q(6) - p(6) + T/2, T) - T/2)/T];
end

function Q = estimates(E, p)
% Estimates from signed relative errors E (rows = repetitions), tau unwrapped around p(6).
T = 1/p(1);
Q = [p(1:5).*(1 + E(:, 1:5)), p(6) + E(:, 6)*T];
end

function s = sci(x)
% siunitx scientific notation, exact zero written as 0.
if x == 0
    s = '0';
else
    s = ['\num{' sprintf('%.1e', x) '}'];
end
end
