function X = synthetic_positions(p, t)
% Synthetic positions X = [xk yk xa ya] from ode45 (RelTol 1e-10, AbsTol 1e-12).
% The ODE starts at t = 0, so a window starting at t0 has tau = mod(-t0, T).

tau = 0;
if numel(p) >= 6, tau = p(6); end
t0 = mod(-tau, 1/p(1));
[alpha, beta] = gait_ode(p, t(:) + t0);
X = forward_kinematics(alpha, beta, p(4), p(5));
end
