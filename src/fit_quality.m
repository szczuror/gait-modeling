function q = fit_quality(X, Xhat)
% Fit measures for positions X = [xk yk xa ya] (data) vs Xhat (model).
% Returns rmse and r2 per coordinate, rmseKnee and rmseAnkle [cm] for the knee
% and ankle positions and rmseAlpha, rmseBeta [rad] for the joint angles.

E = Xhat - X;
q.rmse = sqrt(mean(E.^2, 1));
q.r2 = 1 - sum(E.^2, 1)./sum((X - mean(X, 1)).^2, 1);
q.rmseKnee = sqrt(mean(E(:,1).^2 + E(:,2).^2));
q.rmseAnkle = sqrt(mean(E(:,3).^2 + E(:,4).^2));
[a, b] = inverse_kinematics(X);
[ah, bh] = inverse_kinematics(Xhat);
q.rmseAlpha = sqrt(mean((ah - a).^2));
q.rmseBeta = sqrt(mean((bh - b).^2));
end
