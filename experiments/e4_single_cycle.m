% Estimator on a single gait cycle with 1001 samples (as in real data) vs 5 s of data.
% Gaussian noise, nominal parameters, window starting in the middle of the model cycle.

d = pi/180;
p = [0.95, 18*d, 30*d, 36, 32, 0];
T = 1/p(1);
p(6) = T/2;   % like real data, the window does not start at maximal hip extension

cases = {(0:0.01:5)', (0:1000)'/1000*T};   % 5 s at 100 Hz, one cycle with 1001 samples
caseLabels = {'5 s, 100 Hz', '1 cykl, 1001 próbek'};
sigmas = [0.5, 1];   % noise std [cm]
R = 200;             % repetitions per (case, level)

names = {'$f$', '$\alpha_\mathrm{max}$', '$\beta_\mathrm{max}$', ...
    '$l_\mathrm{f}$', '$l_\mathrm{t}$', '$\tau$'};
nC = numel(cases); nS = numel(sigmas); nP = numel(names);

%% Monte Carlo
EA = zeros(nC, nS, R, nP); EB = EA;   % signed relative errors, stages A and B
flags = zeros(nC, nS, R);
tic;
for c = 1:nC
    t = cases{c};
    X0 = synthetic_positions(p, t);
    for j = 1:nS
        for r = 1:R
            rng(r);   % common random numbers across levels, as in e3_noise
            Xn = add_noise(X0, 'gauss', sigmas(j));
            [pB, pA, flags(c, j, r)] = estimate_params(t, Xn);
            EA(c, j, r, :) = rel_err(pA, p);
            EB(c, j, r, :) = rel_err(pB, p);
        end
    end
end
fprintf('%d fits in %.0f s, failed (exitflag <= 0): %d\n', numel(flags), toc, sum(flags(:) <= 0));

rmsA = squeeze(sqrt(mean(EA.^2, 3)));   % [case, level, parameter]
rmsB = squeeze(sqrt(mean(EB.^2, 3)));
for j = 1:nS
    for c = 1:nC
        fprintf('sigma = %.1f cm, %-20s A %s| B %s\n', sigmas(j), caseLabels{c}, ...
            sprintf('%.2e ', rmsA(c, j, :)), sprintf('%.2e ', rmsB(c, j, :)));
    end
    fprintf('  ratio B (1 cycle / 5 s): %s\n', sprintf('%.2f ', rmsB(2, j, :)./rmsB(1, j, :)));
end

%% Stage A frequency error on noise-free data vs tau and number of cycles
for k = [0, 0.25, 0.5, 0.75]
    q = p; q(6) = k*T;
    t = cases{2};
    X = synthetic_positions(q, t);
    pA = estimate_initial(t, X);
    pB = estimate_params(t, X);
    fprintf('1 cycle, tau/T = %.2f: stage A f %+.3f, beta_max %+.3f, stage B max |rel. err.| %.1e\n', ...
        k, pA(1)/p(1) - 1, pA(3)/p(3) - 1, max(abs(pB(1:5)./p(1:5) - 1)));
end
t = (0:2000)'/1000*T;   % two cycles, same sampling
pA = estimate_initial(t, synthetic_positions(p, t));
fprintf('2 cycles, tau/T = 0.50: stage A f %+.3f\n', pA(1)/p(1) - 1);

%% Table: relative RMSE of stages A and B
rows = cell(nS*nC*2, nP + 3);
i = 0;
for j = 1:nS
    for c = 1:nC
        for s = 1:2
            i = i + 1;
            if s == 1, rm = rmsA; else, rm = rmsB; end
            rows(i, :) = [{sprintf('%g', sigmas(j)), caseLabels{c}, char('A' + s - 1)}, ...
                arrayfun(@(k) sci(rm(c, j, k)), 1:nP, 'UniformOutput', false)];
        end
    end
end
latex_table('e4_single_cycle', [{'$\sigma$ [cm]', 'dane', 'etap'}, names], rows, ...
    ['clc' repmat('c', 1, nP)]);

function e = rel_err(q, p)
% Signed relative error, tau error circular and relative to the true period.
T = 1/p(1);
e = [(q(1:5) - p(1:5))./p(1:5), (mod(q(6) - p(6) + T/2, T) - T/2)/T];
end

function s = sci(x)
% Number in siunitx scientific notation, exact zero written as 0.
if x == 0
    s = '0';
else
    s = ['\num{' sprintf('%.1e', x) '}'];
end
end
