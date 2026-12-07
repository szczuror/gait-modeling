% Estimator test on noise-free ode45 data, nominal parameters and random parameter sets.

d = pi/180;
t = (0:0.01:5)';   % fs = 100 Hz, 5 s
names = {'$f$ [Hz]', '$\alpha_\mathrm{max}$ [$^\circ$]', '$\beta_\mathrm{max}$ [$^\circ$]', ...
    '$l_\mathrm{f}$ [cm]', '$l_\mathrm{t}$ [cm]'};
scale = [1, 1/d, 1/d, 1, 1];   % display units

%% Nominal parameters
p = [0.95, 18*d, 30*d, 36, 32, 0];
X = synthetic_positions(p, t);
tic; [pB, pA, flag] = estimate_params(t, X); tB = toc;
eA = abs(pA(1:5) - p(1:5))./p(1:5);
eB = abs(pB(1:5) - p(1:5))./p(1:5);
q = fit_quality(X, gait_positions(pB, t));
rows = cell(5, 6);
for i = 1:5
    rows(i, :) = {names{i}, sprintf('%.4f', p(i)*scale(i)), sprintf('%.4f', pA(i)*scale(i)), ...
        sci(eA(i)), sprintf('%.4f', pB(i)*scale(i)), sci(eB(i))};
end
latex_table('e2_nominal', {'parametr', 'wartość prawdziwa', 'etap A', 'błąd wzgl. A', ...
    'etap B', 'błąd wzgl. B'}, rows, 'lccccc');
fprintf('Nominal: exitflag %d, %.2f s\n', flag, tB);
fprintf('  rel. err. A: %s\n', sprintf('%.2e ', eA));
fprintf('  rel. err. B: %s\n', sprintf('%.2e ', eB));
fprintf('  tau: A = %.2e s, B = %.2e s\n', pA(6), pB(6));
fprintf('  RMSE knee %.2e cm, ankle %.2e cm, alpha %.2e rad, beta %.2e rad\n', ...
    q.rmseKnee, q.rmseAnkle, q.rmseAlpha, q.rmseBeta);

%% Random parameter sets
rng(2026);
M = 50;
EA = zeros(M, 6); EB = zeros(M, 6); flags = zeros(M, 1);
tic;
for m = 1:M
    f = 0.7 + 0.6*rand;
    p = [f, (10 + 20*rand)*d, (20 + 50*rand)*d, 28 + 22*rand, 28 + 22*rand, rand/f];
    [pB, pA, flags(m)] = estimate_params(t, synthetic_positions(p, t));
    T = 1/f;
    % tau error is circular, relative to T
    EA(m, :) = [abs(pA(1:5) - p(1:5))./p(1:5), abs(mod(pA(6) - p(6) + T/2, T) - T/2)/T];
    EB(m, :) = [abs(pB(1:5) - p(1:5))./p(1:5), abs(mod(pB(6) - p(6) + T/2, T) - T/2)/T];
end
tR = toc;
% relative errors have no units
names6 = {'$f$', '$\alpha_\mathrm{max}$', '$\beta_\mathrm{max}$', '$l_\mathrm{f}$', '$l_\mathrm{t}$', ...
    '$\tau$ (błąd $/T$)'};
rows = cell(6, 5);
for i = 1:6
    rows(i, :) = {names6{i}, sci(median(EA(:, i))), sci(max(EA(:, i))), ...
        sci(median(EB(:, i))), sci(max(EB(:, i)))};
end
latex_table('e2_random', {'parametr', 'mediana A', 'maks. A', 'mediana B', 'maks. B'}, rows, 'lcccc');
fprintf('Random (M = %d): failed %d, %.1f s total\n', M, sum(flags <= 0), tR);
fprintf('  max rel. err. A: %s\n', sprintf('%.2e ', max(EA)));
fprintf('  max rel. err. B: %s\n', sprintf('%.2e ', max(EB)));
fprintf('  median rel. err. A: %s\n', sprintf('%.2e ', median(EA)));

function s = sci(x)
% Number in siunitx scientific notation, exact zero written as 0.
if x == 0
    s = '0';
else
    s = ['\num{' sprintf('%.1e', x) '}'];
end
end
