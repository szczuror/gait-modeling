function [X, T, ok] = extract_sagittal(seg, icStart, icStop, fps)
% Sagittal knee and ankle positions relative to the hip from Plug-in Gait joint centres.
% seg holds the steps of one side (FEP hip, FEO knee, TIO ankle with .x .y .z,
% 1001 x K in mm), icStart and icStop are the initial contacts [frames] and fps is
% the frame rate [Hz]. X is 1001 x 4 x K with [xk yk xa ya] in cm (x forward, y up),
% T holds the K cycle durations [s] and ok is true for steps without missing values.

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
