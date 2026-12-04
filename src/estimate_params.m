function [p, pA, exitflag, out] = estimate_params(t, X)
% Stage B of the estimation, lsqnonlin fit of the model positions started from stage A.
% Returns p = [f, alpha_max, beta_max, l_f, l_t, tau], the stage A result pA,
% exitflag and output of lsqnonlin.

t = t(:);
pA = estimate_initial(t, X);
TA = 1/pA(1);
lb = [0.1, 0, 0, 0, 0, pA(6) - TA/2];
ub = [5, pi/2, 2*pi, 200, 200, pA(6) + TA/2];

opts = optimoptions('lsqnonlin', 'Algorithm', 'trust-region-reflective', ...
    'FunctionTolerance', 1e-12, 'StepTolerance', 1e-12, 'OptimalityTolerance', 1e-12, ...
    'Display', 'off');
res = @(q) reshape(gait_positions(q, t) - X, [], 1);
[p, ~, ~, exitflag, out] = lsqnonlin(res, pA, lb, ub, opts);
p(6) = mod(p(6), 1/p(1));
end
