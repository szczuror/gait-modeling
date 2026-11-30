% E3: wrażliwość estymatora na szum pomiarowy.
% Do pozycji z ode45 (parametry nominalne z E2) dodawany jest szum różnych typów
% i poziomów. Dla każdej pary (typ, poziom) estymacja jest powtarzana R razy,
% a wyniki są uśredniane (błąd RMS, obciążenie, odchylenie standardowe).

fig_style;
d = pi/180;
t = (0:0.01:5)';                       % fs = 100 Hz, 5 s (jak w E2)
p = [0.95, 18*d, 30*d, 36, 32, 0];     % parametry nominalne z E2
T = 1/p(1);
X0 = synthetic_positions(p, t);        % dane bez szumu

types = {'gauss', 'uniform', 'ar1', 'outliers'};
typeLabels = {'gaussowski', 'jednostajny', 'skorelowany AR(1)', 'z obserwacjami odstającymi'};
sigmas = [0.05, 0.1, 0.2, 0.5, 1, 2, 4];   % odchylenie standardowe szumu [cm]
R = 30;                                    % liczba powtórzeń na parę (typ, poziom)
sigmaRef = 1;                              % poziom użyty w wykresie pudełkowym i przykładzie

names = {'$f$', '$\alpha_\mathrm{max}$', '$\beta_\mathrm{max}$', ...
    '$l_\mathrm{f}$', '$l_\mathrm{t}$', '$\tau$'};
nT = numel(types); nS = numel(sigmas); nP = numel(names);

%% Obliczenia (wyniki trzymane w cache, bo to kilkaset dopasowań lsqnonlin)
cfg = struct('p', p, 't', t, 'types', {types}, 'sigmas', sigmas, 'R', R);
cacheDir = fullfile(fileparts(fileparts(which('estimate_params'))), 'results', 'cache');
cacheFile = fullfile(cacheDir, 'e3_noise.mat');
useCache = isfile(cacheFile);
if useCache
    S = load(cacheFile);
    useCache = isequal(S.cfg, cfg);
end

if useCache
    EA = S.EA; EB = S.EB; flags = S.flags; rmseK = S.rmseK; rmseA = S.rmseA;
    fprintf('E3: wyniki wczytane z %s\n', cacheFile);
else
    % EA, EB: błędy względne ze znakiem (etap A i B), wymiary [typ, poziom, powtórzenie, parametr];
    % błąd tau liczony po okręgu, względem okresu T
    EA = zeros(nT, nS, R, nP); EB = EA;
    flags = zeros(nT, nS, R);
    rmseK = zeros(nT, nS, R); rmseA = rmseK;   % RMSE modelu względem danych bez szumu [cm]
    tic;
    for i = 1:nT
        for j = 1:nS
            for r = 1:R
                % wspólne liczby losowe: powtórzenie r ma tę samą bazową realizację
                % dla każdego poziomu, co zmniejsza rozrzut przy porównaniu poziomów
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
        fprintf('E3: szum %-10s gotowy (%.0f s)\n', types{i}, toc);
    end
    if ~isfolder(cacheDir), mkdir(cacheDir); end
    save(cacheFile, 'cfg', 'EA', 'EB', 'flags', 'rmseK', 'rmseA');
end

%% Statystyki po powtórzeniach
rmsA = squeeze(sqrt(mean(EA.^2, 3)));   % [typ, poziom, parametr]
rmsB = squeeze(sqrt(mean(EB.^2, 3)));
biasB = squeeze(mean(EB, 3));
stdB = squeeze(std(EB, 0, 3));
jRef = find(sigmas == sigmaRef, 1);

fprintf('E3: nieudane dopasowania (exitflag <= 0): %d z %d\n', sum(flags(:) <= 0), numel(flags));
for i = 1:nT
    fprintf('Szum %s:\n', types{i});
    for j = 1:nS
        fprintf('  sigma = %4.2f cm  RMS B: %s\n', sigmas(j), sprintf('%.2e ', rmsB(i, j, :)));
    end
    % nachylenie log(błąd) vs log(sigma); ok. 1 oznacza błąd proporcjonalny do szumu
    slope = arrayfun(@(k) polyfit(log(sigmas), log(rmsB(i, :, k)), 1) * [1; 0], 1:nP);
    fprintf('  nachylenie log-log: %s\n', sprintf('%.2f ', slope));
end
fprintf('Obciążenie B przy sigma = %g cm (gauss): %s\n', sigmaRef, sprintf('%.2e ', biasB(1, jRef, :)));
fprintf('Odch. std. B przy sigma = %g cm (gauss): %s\n', sigmaRef, sprintf('%.2e ', stdB(1, jRef, :)));

%% Wykres 1: błąd RMS parametrów w funkcji poziomu szumu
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
    h(end) = plot(sigmas, rmsA(1, :, k), 'k--');   % etap A dla szumu gaussowskiego
    set(gca, 'XScale', 'log', 'YScale', 'log');
    title(names{k});
end
xlabel(tl, '$\sigma$ [cm]', 'Interpreter', 'latex');
ylabel(tl, 'błąd względny (RMS z powtórzeń)', 'Interpreter', 'tex');
lg = legend(h, [cellfun(@(s) ['etap B, ' s], typeLabels, 'UniformOutput', false), {'etap A, gaussowski'}], ...
    'Interpreter', 'tex', 'Orientation', 'horizontal', 'NumColumns', 3);
lg.Layout.Tile = 'north';
save_fig(fig, 'e3_errors');

%% Wykres 2: rozkład błędów etapu B dla różnych typów szumu przy sigma = sigmaRef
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

%% Wykres 3: dokładność odtworzenia trajektorii (model vs dane bez szumu)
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
    % odniesienie: błąd samych zaszumionych danych (dwie współrzędne)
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

%% Wykres 4: przykładowe dopasowanie dla szumu gaussowskiego, sigma = sigmaRef
rng(1);
Xn = add_noise(X0, 'gauss', sigmaRef);
pB = estimate_params(t, Xn);
Xh = gait_positions(pB, t);
fig = figure('Units', 'centimeters', 'Position', [2 2 12 12]);
hold on; axis equal;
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
legend(h(1:4), {'dane zaszumione', 'trajektoria prawdziwa', 'model (kolano)', 'model (kostka)'}, ...
    'Interpreter', 'tex', 'Location', 'southoutside', 'NumColumns', 2);
save_fig(fig, 'e3_example');

%% Tabele
header = [{'$\sigma$ [cm]'}, names];
rows = cell(nS, nP + 1);
for j = 1:nS
    rows(j, :) = [{sprintf('%g', sigmas(j))}, arrayfun(@(k) sci(rmsB(1, j, k)), 1:nP, 'UniformOutput', false)];
end
latex_table('e3_gauss', header, rows, repmat('c', 1, nP + 1));

rows = cell(nT, nP + 2);
for i = 1:nT
    rows(i, :) = [typeLabels(i), arrayfun(@(k) sci(rmsB(i, jRef, k)), 1:nP, 'UniformOutput', false), ...
        {sprintf('%d', sum(flags(i, jRef, :) <= 0))}];
end
latex_table('e3_types', [{'szum'}, names, {'nieudane'}], rows, ['l' repmat('c', 1, nP + 1)]);

function e = rel_err(q, p)
% Błąd względny ze znakiem; dla tau błąd po okręgu, względem prawdziwego okresu.
T = 1/p(1);
e = [(q(1:5) - p(1:5))./p(1:5), (mod(q(6) - p(6) + T/2, T) - T/2)/T];
end

function s = sci(x)
% Zapis naukowy dla siunitx (jak w E2).
if x == 0
    s = '0';
else
    s = ['\num{' sprintf('%.1e', x) '}'];
end
end
