function [X, T, ok] = extract_sagittal(seg, icStart, icStop, fps)
% Sagittal knee and ankle positions relative to the hip from Plug-in Gait joint centres.
% seg: step data of one side (fields FEP hip, FEO knee, TIO ankle with .x .y .z,
% each 1001 x K in mm). icStart, icStop: initial contacts [frames], fps: frame rate [Hz].
% X: 1001 x 4 x K, [xk yk xa ya] in cm (x forward, y up), T: K x 1 cycle durations [s],
% ok: K x 1, true for steps without missing values.

hip = seg.FEP; knee = seg.FEO; ankle = seg.TIO;
K = size(hip.x, 2);

% walking direction of each step from the hip displacement
s = sign(hip.x(end, :) - hip.x(1, :));

X = zeros(size(hip.x, 1), 4, K);
X(:, 1, :) = s.*(knee.x - hip.x)/10;
X(:, 2, :) = (knee.z - hip.z)/10;
X(:, 3, :) = s.*(ankle.x - hip.x)/10;
X(:, 4, :) = (ankle.z - hip.z)/10;

T = (icStop(:) - icStart(:))/fps;
ok = squeeze(all(isfinite(X), [1 2])) & isfinite(T) & T > 0;
ok = ok(:);
end
