% Model solution in closed form and by ode45, joint trajectories, ode45 error vs RelTol.

fig_style;
d = pi/180;
p = [0.95, 18*d, 30*d, 36, 32, 0];
T = 1/p(1);

%% Angles over two cycles
t = linspace(0, 2*T, 2001)';
[a, b, g] = gait_angles(p, t);
[ao, bo, go] = gait_ode(p, t);
k = 1:40:numel(t);

fig = figure('Units', 'centimeters', 'Position', [2 2 16 14]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
series = {a/d, ao/d, '$\alpha$ [$^\circ$]'; b/d, bo/d, '$\beta$ [$^\circ$]'; g, go, '$\gamma$ [--]'};
for i = 1:3
    nexttile;
    plot(t, series{i, 1}, '-'); hold on;
    plot(t(k), series{i, 2}(k), 'o', 'MarkerSize', 4);
    ylabel(series{i, 3});
    xlim([0, 2*T]);
end
xlabel(tl, '$t$ [s]', 'Interpreter', 'latex');
lg = legend('wzór zamknięty', 'ode45', 'Interpreter', 'tex', 'Orientation', 'horizontal');
lg.Layout.Tile = 'north';
save_fig(fig, 'e1_angles');

%% Knee and ankle trajectories with stick figures
t1 = linspace(0, T, 1001)';
X = gait_positions(p, t1);
fig = figure('Units', 'centimeters', 'Position', [2 2 12 14]);
hold on; axis equal;
h(1) = plot(X(:,1), X(:,2), 'b-');
h(2) = plot(X(:,3), X(:,4), 'r-');
ts = (0:5)'/6*T;
Xs = gait_positions(p, ts);
c = gray(numel(ts) + 2);
for i = 1:numel(ts)
    h(2+i) = plot([0, Xs(i,1), Xs(i,3)], [0, Xs(i,2), Xs(i,4)], 'o-', ...
        'Color', c(i,:), 'MarkerFaceColor', c(i,:), 'MarkerSize', 4, 'LineWidth', 1);
end
plot(0, 0, 'ks', 'MarkerFaceColor', 'k');
uistack(h(1:2), 'top');
axis padded;
xlabel('$x$ [cm]'); ylabel('$y$ [cm]');
labels = [{'$(x_\mathrm{k}, y_\mathrm{k})$', '$(x_\mathrm{a}, y_\mathrm{a})$'}, ...
    arrayfun(@(s) sprintf('$t = %.2f$ s', s), ts', 'UniformOutput', false)];
legend(h, labels, 'Location', 'eastoutside');
save_fig(fig, 'e1_trajectories');

%% ode45 error for several RelTol values
relTols = [1e-3, 1e-6, 1e-8, 1e-10];
rows = cell(numel(relTols), 4);
for i = 1:numel(relTols)
    [ao, bo, ~, n] = gait_ode(p, t, relTols(i), relTols(i)/100);
    ea = max(abs(ao - a)); eb = max(abs(bo - b));
    rows(i, :) = {sprintf('\\num{%.0e}', relTols(i)), sprintf('\\num{%.1e}', ea), ...
        sprintf('\\num{%.1e}', eb), sprintf('%d', n)};
    fprintf('RelTol %.0e: max|da| = %.2e, max|db| = %.2e rad, steps = %d\n', relTols(i), ea, eb, n);
end
latex_table('e1_ode_error', {'RelTol', '$\max|\Delta\alpha|$ [rad]', ...
    '$\max|\Delta\beta|$ [rad]', 'liczba kroków'}, rows, 'cccc');

%% Knee angle humps (first half-cycle = swing, second = stance)
tf = linspace(0, T, 200001)';
[~, bf] = gait_angles(p, tf);
first = tf < T/2;
[b1, i1] = max(bf(first));
[b2, i2] = max(bf(~first));
tSecond = tf(~first);
fprintf('beta humps: %.2f deg at t = %.3f s, %.2f deg at t = %.3f s\n', ...
    b1/d, tf(i1), b2/d, tSecond(i2));
