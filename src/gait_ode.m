function [alpha, beta, gamma, nSteps] = gait_ode(p, t, relTol, absTol)
% Numerical solution of system (1) with ode45.
% Initial conditions from the task at t = 0, tau (p(6)) is not used here.

if nargin < 3, relTol = 1e-10; end
if nargin < 4, absTol = 1e-12; end
f = p(1); amax = p(2); bmax = p(3);

opts = odeset('RelTol', relTol, 'AbsTol', absTol);
sol = ode45(@(~, y) rhs(y, f, amax, bmax), [0, max(t)], [-amax; 0; 0], opts);
Y = deval(sol, t(:)).';
nSteps = numel(sol.x) - 1;

alpha = Y(:, 1); beta = Y(:, 2); gamma = Y(:, 3);
end

function dy = rhs(y, f, amax, bmax)
% Right-hand side of system (1).
a = y(1); g = y(3);
th = mod(atan2(g, a/amax), 2*pi);
dy = [-2*pi*f*amax*g;
    4/3*g^2*bmax + 8/3*g*a*bmax/amax*th;
    2*pi*f/amax*a];
end
