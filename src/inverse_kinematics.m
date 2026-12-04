function [alpha, beta, lf, lt] = inverse_kinematics(X)
% Joint angles and per-sample segment lengths from positions X = [xk yk xa ya].

xk = X(:, 1); yk = X(:, 2); xa = X(:, 3); ya = X(:, 4);
alpha = atan2(xk, -yk);
beta = alpha + atan2(xk - xa, yk - ya);
lf = hypot(xk, yk);
lt = hypot(xk - xa, yk - ya);
end
