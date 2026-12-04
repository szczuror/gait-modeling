function [alpha, beta, gamma] = gait_angles(p, t)
% Closed-form solution of system (1).
% p = [f, alpha_max, beta_max, l_f, l_t, tau], optional tau shifts the cycle start.

f = p(1); amax = p(2); bmax = p(3);
tau = 0;
if numel(p) >= 6, tau = p(6); end

w = 2*pi*f;
s = t(:) - tau;
alpha = -amax*cos(w*s);
gamma = -sin(w*s);
theta = mod(w*s + pi, 2*pi);   % equal to atan2(gamma, alpha/amax) mod 2*pi
beta = 2*bmax/(3*pi*f) * theta .* sin(w*s).^2;
end
