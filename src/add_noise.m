function Xn = add_noise(X, type, sigma)
% Add measurement noise to positions X = [xk yk xa ya].
% Every type has standard deviation sigma [cm] per coordinate, so types are comparable.
%   'gauss'    - white Gaussian noise
%   'uniform'  - white uniform noise
%   'ar1'      - time-correlated AR(1) noise, phi = 0.9
%   'outliers' - Gaussian mixture, 5% of samples have 5 times larger std

sz = size(X);
switch type
    case 'gauss'
        E = randn(sz);
    case 'uniform'
        E = sqrt(3)*(2*rand(sz) - 1);   % unit variance
    case 'ar1'
        phi = 0.9;
        % initial state drawn from the stationary distribution, so variance is constant from the start
        zi = phi*randn(1, sz(2));
        E = filter(sqrt(1 - phi^2), [1, -phi], randn(sz), zi);
    case 'outliers'
        pOut = 0.05; k = 5;
        s1 = 1/sqrt(1 - pOut + pOut*k^2);   % normalize to unit variance
        E = s1*randn(sz).*(1 + (k - 1)*(rand(sz) < pOut));
    otherwise
        error('add_noise:type', 'Unknown noise type: %s', type);
end
Xn = X + sigma*E;
end
