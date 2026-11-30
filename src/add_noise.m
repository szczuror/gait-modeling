function Xn = add_noise(X, type, sigma)
% Dodaje szum pomiarowy do pozycji X = [xk yk xa ya].
% Każdy typ szumu ma odchylenie standardowe sigma [cm] w każdej współrzędnej,
% więc różne typy można porównywać przy tym samym poziomie szumu.
%   'gauss'    - biały szum gaussowski
%   'uniform'  - biały szum o rozkładzie jednostajnym
%   'ar1'      - szum skorelowany w czasie (proces AR(1), phi = 0.9)
%   'outliers' - mieszanina gaussowska: 5% próbek ma 5 razy większe odchylenie

sz = size(X);
switch type
    case 'gauss'
        E = randn(sz);
    case 'uniform'
        E = sqrt(3)*(2*rand(sz) - 1);   % wariancja jednostkowa
    case 'ar1'
        phi = 0.9;
        % stan początkowy z rozkładu stacjonarnego, żeby wariancja była stała od pierwszej próbki
        zi = phi*randn(1, sz(2));
        E = filter(sqrt(1 - phi^2), [1, -phi], randn(sz), zi);
    case 'outliers'
        pOut = 0.05; k = 5;
        s1 = 1/sqrt(1 - pOut + pOut*k^2);   % normalizacja do wariancji jednostkowej
        E = s1*randn(sz).*(1 + (k - 1)*(rand(sz) < pOut));
    otherwise
        error('add_noise:type', 'Nieznany typ szumu: %s', type);
end
Xn = X + sigma*E;
end
