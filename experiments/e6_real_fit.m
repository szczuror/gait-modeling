% Model fit to real gait cycles (Van Criekinge et al. 2023), one fit per cycle.
% Fit quality, population distribution of the parameters and where the model fails.

fig_style;
d = pi/180;
root = fileparts(fileparts(which('estimate_params')));
D = load(fullfile(root, 'data', 'processed', 'able_bodied_sagittal.mat'), ...
    'X', 'T', 'tn', 'subj', 'side', 'nMissing', 'nCorrupt');
N = numel(D.T);
pc = 100*D.tn;   % percent of the gait cycle

%% Fits (cached)
cacheDir = fullfile(root, 'results', 'cache');
cacheFile = fullfile(cacheDir, 'e6.mat');
if isfile(cacheFile)
    load(cacheFile, 'P', 'flags', 'Q');
    fprintf('fits loaded from %s\n', cacheFile);
else
    P = zeros(N, 6); flags = zeros(N, 1);
    Q = repmat(struct('rmse', [], 'r2', [], 'rmseKnee', [], 'rmseAnkle', [], ...
        'rmseAlpha', [], 'rmseBeta', []), N, 1);
    tic;
    for n = 1:N
        t = D.tn*D.T(n);
        [P(n, :), ~, flags(n)] = estimate_params(t, D.X(:, :, n));
        Q(n) = fit_quality(D.X(:, :, n), gait_positions(P(n, :), t));
    end
    fprintf('%d fits in %.0f s\n', N, toc);
    if ~isfolder(cacheDir), mkdir(cacheDir); end
    save(cacheFile, 'P', 'flags', 'Q');
end

% joint angles of the data and of the fitted model [deg], 1001 x N
aD = zeros(numel(pc), N); bD = aD; aM = aD; bM = aD;
for n = 1:N
    [aD(:, n), bD(:, n)] = inverse_kinematics(D.X(:, :, n));
    [aM(:, n), bM(:, n)] = gait_angles(P(n, :), D.tn*D.T(n));
end
aD = aD/d; bD = bD/d; aM = aM/d; bM = bM/d;

%% Fit measures
ok = flags > 0;
fprintf('%d cycles, %d subjects, failed fits (exitflag <= 0): %d\n', ...
    N, numel(unique(D.subj)), sum(~ok));
fT = P(:, 1).*D.T;
fprintf('f*T_c: median %.3f, range %.3f-%.3f, corr(f, 1/T_c) %.3f\n', ...
    median(fT(ok)), min(fT(ok)), max(fT(ok)), corr1(P(ok, 1), 1./D.T(ok)));

rmseK = [Q.rmseKnee]'; rmseA = [Q.rmseAnkle]';
r2 = vertcat(Q.r2); rmseAl = [Q.rmseAlpha]'/d; rmseBe = [Q.rmseBeta]'/d;
M = [P(:, 1), P(:, 2:3)/d, P(:, 4:5), P(:, 6).*P(:, 1), rmseK, rmseA, r2, rmseAl, rmseBe];
Mnames = {'f [Hz]', 'alpha_max [deg]', 'beta_max [deg]', 'l_f [cm]', 'l_t [cm]', 'tau*f', ...
    'RMSE knee [cm]', 'RMSE ankle [cm]', 'R2 xk', 'R2 yk', 'R2 xa', 'R2 ya', ...
    'RMSE alpha [deg]', 'RMSE beta [deg]'};

% medians per subject, so subjects with more cycles do not weigh more
[g, ids] = findgroups(D.subj(ok));
Ms = splitapply(@(x) median(x, 1), M(ok, :), g);
fprintf('Per-subject medians (%d subjects): median (IQR)\n', numel(ids));
for k = 1:numel(Mnames)
    fprintf('  %-17s %8.3f (%.3f-%.3f)   per cycle: %8.3f\n', Mnames{k}, median(Ms(:, k)), ...
        prctile(Ms(:, k), 25), prctile(Ms(:, k), 75), median(M(ok, k)));
end

%% Where the model differs from the data
fprintf('mean alpha in cycle (model 0): median %.1f deg (IQR %.1f-%.1f)\n', ...
    median(mean(aD(:, ok))), prctile(mean(aD(:, ok)), 25), prctile(mean(aD(:, ok)), 75));
fprintf('alpha range: data median %.1f deg, model 2*alpha_max median %.1f deg\n', ...
    median(max(aD(:, ok)) - min(aD(:, ok))), median(2*P(ok, 2)/d));
fprintf('min beta: data median %.1f deg (IQR %.1f-%.1f), model 0\n', ...
    median(min(bD(:, ok))), prctile(min(bD(:, ok)), 25), prctile(min(bD(:, ok)), 75));

% humps of beta: stance (small) in the first half, swing (large) in the second
h1 = pc <= 50; h2 = ~h1;
[hD1, iD1] = max(bD(h1, ok)); [hD2, iD2] = max(bD(h2, ok));
[hM1, iM1] = max(bM(h1, ok)); [hM2, iM2] = max(bM(h2, ok));
p1 = pc(h1); p2 = pc(h2);
fprintf('stance hump: data %.1f deg at %.1f %%, model %.1f deg at %.1f %% (medians)\n', ...
    median(hD1), median(p1(iD1)), median(hM1), median(p1(iM1)));
fprintf('swing hump:  data %.1f deg at %.1f %%, model %.1f deg at %.1f %% (medians)\n', ...
    median(hD2), median(p2(iD2)), median(hM2), median(p2(iM2)));
fprintf('hump ratio swing/stance: data median %.2f (IQR %.2f-%.2f), model constant 2.79\n', ...
    median(hD2./hD1), prctile(hD2./hD1, 25), prctile(hD2./hD1, 75));
fprintf('alpha minimum: data at %.1f %%, model (tau*f) at %.1f %% (medians)\n', ...
    median(pc(argmin(aD(:, ok)))), 100*median(P(ok, 6).*P(ok, 1)));
[~, iA2] = max(aD(h2, ok));
fprintf('alpha maximum in second half: data at %.1f %% (median), alpha at 100 %% - max %.1f deg\n', ...
    median(p2(iA2)), median(aD(end, ok) - max(aD(h2, ok))));
% knee extension: beta minima in mid cycle and at the end of the cycle
m1 = pc >= 25 & pc <= 60; m2 = pc >= 80;
pm1 = pc(m1); pm2 = pc(m2);
[~, j1] = min(bD(m1, ok)); [~, j2] = min(bD(m2, ok));
fprintf('beta minima in data at %.1f %% and %.1f %%, distance %.1f %% of cycle; model T/2 = %.1f %%\n', ...
    median(pm1(j1)), median(pm2(j2)), median(pm2(j2) - pm1(j1)), 100*median(0.5./fT(ok)));
tc = P(ok, 6)./D.T(ok); hc = 0.5./fT(ok);   % tau and T/2 as fractions of T_c
fprintf('model beta zeros at %.1f %%, %.1f %%, %.1f %% of cycle (medians)\n', ...
    100*median(tc - hc), 100*median(tc), 100*median(tc + hc));
fprintf('corr(beta_max/f, max beta of data) %.3f, corr(beta_max, max beta of data) %.3f\n', ...
    corr1(P(ok, 3)./P(ok, 1), max(bD(:, ok))'), corr1(P(ok, 3), max(bD(:, ok))'));

%% Degenerate fits (beta_max near 0) checked from many starting points
deg = find(ok & P(:, 3) < 5*d)';
fprintf('beta_max < 5 deg: %d cycles of subjects %s\n', numel(deg), mat2str(unique(D.subj(deg))'));
opts = optimoptions('lsqnonlin', 'Algorithm', 'trust-region-reflective', 'FunctionTolerance', 1e-12, ...
    'StepTolerance', 1e-12, 'OptimalityTolerance', 1e-12, 'Display', 'off');
ratio = zeros(size(deg));
for i = 1:numel(deg)
    n = deg(i); t = D.tn*D.T(n); Xn = D.X(:, :, n); Tn = D.T(n);
    res = @(q) reshape(gait_positions(q, t) - Xn, [], 1);
    best = inf;
    for fm = 0.8:0.1:1.2
        for tf = 0:0.125:0.875
            q0 = [fm/Tn, 20*d, 40*d, P(n, 4:5), tf*Tn];
            [~, S] = lsqnonlin(res, q0, [0.1 0 0 0 0 -2*Tn], [5 pi/2 2*pi 200 200 3*Tn], opts);
            best = min(best, S);
        end
    end
    ratio(i) = sum(res(P(n, :)).^2)/best;
end
fprintf('cost of the fit / best of 40 starts: max %.4f\n', max(ratio));

%% Table: population summary, medians per subject
rows = {
    '$\hat{f}$ [Hz]', '%.3f'; '$\hat{\alpha}_\mathrm{max}$ [\si{\degree}]', '%.1f';
    '$\hat{\beta}_\mathrm{max}$ [\si{\degree}]', '%.1f'; '$\hat{l}_\mathrm{f}$ [cm]', '%.1f';
    '$\hat{l}_\mathrm{t}$ [cm]', '%.1f'; '$\hat{\tau}\hat{f}$', '%.3f';
    '$\RMSE_\mathrm{k}$ [cm]', '%.2f'; '$\RMSE_\mathrm{a}$ [cm]', '%.2f';
    '$R^2$ dla $\xk$', '%.3f'; '$R^2$ dla $\yk$', '%.3f';
    '$R^2$ dla $\xa$', '%.3f'; '$R^2$ dla $\ya$', '%.3f';
    '$\RMSE_\alpha$ [\si{\degree}]', '%.1f'; '$\RMSE_\beta$ [\si{\degree}]', '%.1f'};
cells = cell(size(rows, 1), 2);
for k = 1:size(rows, 1)
    fmt = rows{k, 2};
    cells(k, :) = {rows{k, 1}, sprintf([fmt ' (' fmt '--' fmt ')'], median(Ms(:, k)), ...
        prctile(Ms(:, k), 25), prctile(Ms(:, k), 75))};
end
latex_table('e6_summary', {'wielkość', 'mediana (IQR)'}, cells, 'lc');

%% Figure: best, median and worst fit (mean of knee and ankle RMSE)
cA = [0 0.447 0.741]; cB = [0.85 0.325 0.098];
e = (rmseK + rmseA)/2; e(~ok) = NaN;
[~, iBest] = min(e); [~, iWorst] = max(e);
[~, iMed] = min(abs(e - median(e, 'omitnan')));
sel = [iBest, iMed, iWorst];
labels = {'najlepsze', 'medianowe', 'najgorsze'};
fig = figure('Units', 'centimeters', 'Position', [2 2 16 19]);
tiledlayout(3, 2, 'TileSpacing', 'compact');
for r = 1:3
    n = sel(r);
    fprintf('Example %s: subject %d, side %s, RMSE knee %.2f, ankle %.2f cm\n', labels{r}, ...
        D.subj(n), D.side(n), rmseK(n), rmseA(n));
    nexttile;
    plot(pc, aD(:, n), '-', 'Color', cA); hold on;
    plot(pc, aM(:, n), '--', 'Color', cA);
    plot(pc, bD(:, n), '-', 'Color', cB);
    plot(pc, bM(:, n), '--', 'Color', cB);
    xlim([0 100]); ylabel('kąt [\circ]', 'Interpreter', 'tex');
    title(sprintf('(%c) %s, kąty', 'a' + 2*(r - 1), labels{r}), 'Interpreter', 'tex');
    if r == 3, xlabel('% cyklu chodu', 'Interpreter', 'tex'); end
    if r == 1
        legend('$\alpha$, dane', '$\alpha$, model', '$\beta$, dane', '$\beta$, model', ...
            'Location', 'northwest', 'FontSize', 7);
    end
    nexttile;
    Xd = D.X(:, :, n); Xm = gait_positions(P(n, :), D.tn*D.T(n));
    plot(Xd(:, 1), Xd(:, 2), '-', 'Color', cA); hold on; axis equal;
    plot(Xm(:, 1), Xm(:, 2), '--', 'Color', cA);
    plot(Xd(:, 3), Xd(:, 4), '-', 'Color', cB);
    plot(Xm(:, 3), Xm(:, 4), '--', 'Color', cB);
    plot(0, 0, 'ks', 'MarkerFaceColor', 'k');
    ylabel('$y$ [cm]');
    title(sprintf('(%c) %s, trajektorie', 'b' + 2*(r - 1), labels{r}), 'Interpreter', 'tex');
    if r == 3, xlabel('$x$ [cm]'); end
    if r == 1
        legend('kolano, dane', 'kolano, model', 'kostka, dane', 'kostka, model', ...
            'Location', 'eastoutside', 'FontSize', 7);
    end
end
save_fig(fig, 'e6_examples');

%% Figure: parameter distributions over subjects with the values from the task
pn = {'$\hat{f}$ [Hz]', '$\hat{\alpha}_\mathrm{max}$ [$^\circ$]', ...
    '$\hat{\beta}_\mathrm{max}$ [$^\circ$]', '$\hat{l}_\mathrm{f}$ [cm]', '$\hat{l}_\mathrm{t}$ [cm]'};
nominal = [0.95, 18, 30, 36, 32];
fig = figure('Units', 'centimeters', 'Position', [2 2 16 6]);
tiledlayout(1, 5, 'TileSpacing', 'compact');
for k = 1:5
    nexttile;
    boxchart(ones(numel(ids), 1), Ms(:, k), 'BoxFaceColor', cA, 'MarkerColor', cA);
    hold on;
    h = plot(1, nominal(k), 'd', 'Color', cB, 'MarkerFaceColor', cB, 'MarkerSize', 6);
    xticks([]); title(pn{k}, 'FontWeight', 'normal');
end
lg = legend(h, 'wartość z treści zadania', 'Interpreter', 'tex', 'Orientation', 'horizontal');
lg.Layout.Tile = 'south';
save_fig(fig, 'e6_params');

%% Figure: fitted frequency vs inverse cycle duration
fig = figure('Units', 'centimeters', 'Position', [2 2 10 9]);
fr = 1./D.T(ok);
plot(fr, P(ok, 1), '.', 'Color', cA, 'MarkerSize', 6); hold on;
lim = [min([fr; P(ok, 1)]) - 0.02, max([fr; P(ok, 1)]) + 0.02];
plot(lim, lim, 'k--');
axis equal; xlim(lim); ylim(lim);
xlabel('$1/T_\mathrm{c}$ [Hz]'); ylabel('$\hat{f}$ [Hz]');
legend('cykle', '$\hat{f} = 1/T_\mathrm{c}$', 'Location', 'northwest');
save_fig(fig, 'e6_freq');

%% Figure: mean angles of data and model, mean residual +- std over cycles
rA = aD(:, ok) - aM(:, ok); rB = bD(:, ok) - bM(:, ok);
fig = figure('Units', 'centimeters', 'Position', [2 2 16 10]);
tiledlayout(2, 2, 'TileSpacing', 'compact');
ang = {aD, aM, rA, '\alpha', cA; bD, bM, rB, '\beta', cB};
for k = 1:2
    nexttile(k);
    plot(pc, mean(ang{k, 1}(:, ok), 2), '-', 'Color', ang{k, 5}); hold on;
    plot(pc, mean(ang{k, 2}(:, ok), 2), '--', 'Color', ang{k, 5});
    xlim([0 100]); ylabel(sprintf('$%s$ [$^\\circ$]', ang{k, 4}));
    title(sprintf('(%c) średni przebieg %s', 'a' + k - 1, ang{k, 4}), 'Interpreter', 'tex');
    legend('dane', 'model', 'Location', 'best');
    nexttile(k + 2);
    m = mean(ang{k, 3}, 2); s = std(ang{k, 3}, 0, 2);
    fill([pc; flipud(pc)], [m - s; flipud(m + s)], ang{k, 5}, 'FaceAlpha', 0.2, ...
        'EdgeColor', 'none'); hold on;
    plot(pc, m, '-', 'Color', ang{k, 5});
    yline(0, 'k:');
    xlim([0 100]); xlabel('% cyklu chodu', 'Interpreter', 'tex');
    ylabel(sprintf('$%s - %s_\\mathrm{m}$ [$^\\circ$]', ang{k, 4}, ang{k, 4}));
    title(sprintf('(%c) residuum %s', 'c' + k - 1, ang{k, 4}), 'Interpreter', 'tex');
    legend('\pm odch. std', 'średnia', 'Interpreter', 'tex', 'Location', 'best');
end
save_fig(fig, 'e6_residuals');
fprintf('residual alpha: mean %.1f deg, largest |mean| %.1f deg at %.1f %%\n', ...
    mean(rA, 'all'), max(abs(mean(rA, 2))), pc(argmax(abs(mean(rA, 2)))));
fprintf('residual beta: largest |mean| %.1f deg at %.1f %%\n', ...
    max(abs(mean(rB, 2))), pc(argmax(abs(mean(rB, 2)))));
fprintf('residual beta: min of mean %.1f deg at %.1f %%\n', min(mean(rB, 2)), pc(argmax(-mean(rB, 2))));

function k = argmax(A)
% Index of the maximum.
[~, k] = max(A);
end

function k = argmin(A)
% Index of the minimum.
[~, k] = min(A);
end

function r = corr1(x, y)
% Pearson correlation of two vectors.
c = corrcoef(x, y);
r = c(1, 2);
end
