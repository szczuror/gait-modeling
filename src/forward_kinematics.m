function X = forward_kinematics(alpha, beta, lf, lt)
% Positions X = [xk yk xa ya] from the joint angles, hip at (0,0).

alpha = alpha(:); beta = beta(:);

xk = lf*sin(alpha);
yk = -lf*cos(alpha);
xa = xk - lt*sin(beta - alpha);
ya = yk - lt*cos(beta - alpha);
X = [xk, yk, xa, ya];
end
