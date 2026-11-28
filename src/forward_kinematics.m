function X = forward_kinematics(alpha, beta, lf, lt)
% Joint angles -> positions X = [xk yk xa ya], hip at (0,0).

alpha = alpha(:); beta = beta(:);

xk = lf*sin(alpha);
yk = -lf*cos(alpha);
xa = xk - lt*sin(beta - alpha);
ya = yk - lt*cos(beta - alpha);
X = [xk, yk, xa, ya];
end
