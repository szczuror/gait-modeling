function X = gait_positions(p, t)
% Model positions X = [xk yk xa ya] at times t (closed form).

[alpha, beta] = gait_angles(p, t);
X = forward_kinematics(alpha, beta, p(4), p(5));
end
