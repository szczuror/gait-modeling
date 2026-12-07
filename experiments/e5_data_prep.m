% Real gait data (Van Criekinge et al. 2023), extraction of sagittal knee and ankle
% positions relative to the hip, data summary and an example cycle.

fig_style;
root = fileparts(fileparts(which('extract_sagittal')));
rawFile = fullfile(root, 'data', 'MAT_normalizedData_AbleBodiedAdults_v06-03-23.mat');
outFile = fullfile(root, 'data', 'processed', 'able_bodied_sagittal.mat');

%% Extraction (the raw file has 6 GB, so it is loaded once and the extract is saved)
if ~isfile(outFile)
    tic;
    load(rawFile, 'Sub');
    fprintf('raw data loaded in %.0f s\n', toc);

    sides = 'LR';
    % left leg from left steps, right leg from right steps
    fields = {'LsideSegm_LsideData', 'RsideSegm_RsideData'};
    % within-cycle change of a 3D segment length above maxJump [cm] means corrupt data
    maxJump = 20;
    C = {};   % one row per (subject, side)
    nMissing = [0 0]; nCorrupt = [0 0];
    for i = 1:numel(Sub)
        ev = Sub(i).events; mc = Sub(i).meas_char; sc = Sub(i).sub_char;
        for j = 1:2
            seg = Sub(i).(fields{j});
            if isempty(seg) || ~isfield(seg, 'FEP'), continue; end
            icStart = ev.([sides(j) '_ICstart']); icStop = ev.([sides(j) '_ICstop']);
            [X, T, ok] = extract_sagittal(seg, icStart, icStop, mc.VideoFrameRate);
            dirFlag = mc.(['Direction_' sides(j)]);
            assert(numel(icStart) == numel(ok) && numel(dirFlag) == numel(ok), ...
                'events do not match steps');

            % 3D segment lengths and the distance between the two knee centres
            d3 = @(a, b) sqrt((seg.(a).x - seg.(b).x).^2 + (seg.(a).y - seg.(b).y).^2 + ...
                (seg.(a).z - seg.(b).z).^2)/10;
            lf3 = d3('FEP', 'FEO'); lt3 = d3('FEO', 'TIO'); dKnee = d3('FEO', 'TIP');
            corrupt = ok & (max(lf3)' - min(lf3)' > maxJump | max(lt3)' - min(lt3)' > maxJump);
            nMissing(j) = nMissing(j) + sum(~ok);
            nCorrupt(j) = nCorrupt(j) + sum(corrupt);
            ok = ok & ~corrupt;
            dirSign = sign(seg.FEP.x(end, :) - seg.FEP.x(1, :));

            n = sum(ok);
            C(end+1, :) = {X(:, :, ok), T(ok), repmat(i, n, 1), repmat(sides(j), n, 1), ...
                repmat(sc.Age, n, 1), repmat(sc.LegLength/10, n, 1), ...
                seg.HipAngles.x(:, ok), seg.KneeAngles.x(:, ok), ...
                lf3(:, ok), lt3(:, ok), mean(dKnee(:, ok))', ...
                dirSign(ok)', reshape(dirFlag(ok), [], 1)}; %#ok<SAGROW>
        end
    end
    clear Sub

    X = cat(3, C{:, 1}); T = vertcat(C{:, 2}); subj = vertcat(C{:, 3}); side = vertcat(C{:, 4});
    age = vertcat(C{:, 5}); legLength = vertcat(C{:, 6});
    hipAngle = [C{:, 7}]; kneeAngle = [C{:, 8}];          % Vicon sagittal angles [deg]
    lf3 = [C{:, 9}]; lt3 = [C{:, 10}]; dKnee = vertcat(C{:, 11});
    dirSign = vertcat(C{:, 12}); dirFlag = vertcat(C{:, 13});
    tn = (0:size(X, 1) - 1)'/(size(X, 1) - 1);           % normalised time, t = tn*T
    if ~isfolder(fileparts(outFile)), mkdir(fileparts(outFile)); end
    save(outFile, 'X', 'T', 'tn', 'subj', 'side', 'age', 'legLength', 'hipAngle', 'kneeAngle', ...
        'lf3', 'lt3', 'dKnee', 'dirSign', 'dirFlag', 'nMissing', 'nCorrupt', 'maxJump');
    fprintf('extract saved to %s (%.0f s)\n', outFile, toc);
end
load(outFile);

%% Summary
d = pi/180;
N = numel(T);
nL = sum(side == 'L'); nR = sum(side == 'R');
fprintf(['%d subjects, %d cycles (L %d, R %d), rejected: missing values L %d, R %d, ' ...
    'length jump > %g cm L %d, R %d\n'], numel(unique(subj)), N, nL, nR, nMissing, maxJump, nCorrupt);
fprintf('Age %g-%g years\n', min(age), max(age));
fprintf('T: median %.3f s, IQR %.3f-%.3f, range %.3f-%.3f s\n', median(T), prctile(T, 25), ...
    prctile(T, 75), min(T), max(T));
fprintf('Hip moves forward in all cycles: %d, Direction flag = +1 in %d of %d cycles\n', ...
    all(dirSign > 0), sum(dirFlag > 0), N);
fprintf('|FEO - TIP|: median %.2f cm, range %.2f-%.2f cm\n', median(dKnee), min(dKnee), max(dKnee));

% segment lengths, 3D vs projected on the sagittal plane, per sample
lf2 = squeeze(hypot(X(:, 1, :), X(:, 2, :)));
lt2 = squeeze(hypot(X(:, 1, :) - X(:, 3, :), X(:, 2, :) - X(:, 4, :)));
L = {lf3, lf2, lt3, lt2};
Lnames = {'l_f 3D', 'l_f 2D', 'l_t 3D', 'l_t 2D'};
Lmed = zeros(N, 4); Lstd = Lmed; Lrng = Lmed;
for k = 1:4
    Lmed(:, k) = median(L{k})'; Lstd(:, k) = std(L{k})'; Lrng(:, k) = (max(L{k}) - min(L{k}))';
    fprintf('%s: median %.1f cm (IQR %.1f-%.1f), within-cycle std %.2f cm, range %.2f cm (medians)\n', ...
        Lnames{k}, median(Lmed(:, k)), prctile(Lmed(:, k), 25), prctile(Lmed(:, k), 75), ...
        median(Lstd(:, k)), median(Lrng(:, k)));
    fprintf('    within-cycle range: 90th/99th percentile %.2f / %.2f cm, max %.2f cm\n', ...
        prctile(Lrng(:, k), 90), prctile(Lrng(:, k), 99), max(Lrng(:, k)));
end
fprintf('projected / 3D length, median over samples: l_f %.4f, l_t %.4f\n', ...
    median(lf2./lf3, 'all'), median(lt2./lt3, 'all'));

% angles from positions vs Vicon angles
alpha = zeros(size(lf2)); beta = alpha;
for n = 1:N
    [alpha(:, n), beta(:, n)] = inverse_kinematics(X(:, :, n));
end
alpha = alpha/d; beta = beta/d;
dA = alpha - hipAngle; dB = beta - kneeAngle;
% Vicon angles have gaps in a few cycles, those cycles are skipped here
fprintf('alpha - hip angle: mean %.1f deg, within-cycle std %.1f deg (medians of %d cycles)\n', ...
    median(mean(dA), 'omitnan'), median(std(dA), 'omitnan'), sum(all(isfinite(dA))));
fprintf('beta - knee angle: mean %.1f deg, within-cycle std %.1f deg (medians of %d cycles)\n', ...
    median(mean(dB), 'omitnan'), median(std(dB), 'omitnan'), sum(all(isfinite(dB))));
fprintf('alpha at initial contact: median %.1f deg, min of alpha at %.1f %% of cycle (median)\n', ...
    median(alpha(1, :)), median((argmin(alpha) - 1)/10));
fprintf('beta: max median %.1f deg, min median %.1f deg\n', median(max(beta)), median(min(beta)));

%% Tables
iqr3 = @(v, fmt) sprintf([fmt ' (' fmt '--' fmt ')'], median(v), prctile(v, 25), prctile(v, 75));
rows = {
    'liczba osób', sprintf('%d', numel(unique(subj)));
    'wiek [lata]', sprintf('%g--%g', min(age), max(age));
    'liczba cykli (lewa / prawa kończyna)', sprintf('%d (%d / %d)', N, nL, nR);
    'odrzucone cykle z brakami danych', sprintf('%d', sum(nMissing));
    'odrzucone cykle z uszkodzonymi danymi', sprintf('%d', sum(nCorrupt));
    '$T_\mathrm{c}$ [s], mediana (IQR)', iqr3(T, '%.2f');
    '$T_\mathrm{c}$ [s], zakres', sprintf('%.2f--%.2f', min(T), max(T))};
latex_table('e5_data', {'wielkość', 'wartość'}, rows, 'lc');

rows = cell(3, 5);
rows(:, 1) = {'mediana w cyklu, mediana (IQR)'; 'odch. std w cyklu, mediana'; ...
    'zakres w cyklu, mediana'};
for k = 1:4
    rows(:, k + 1) = {iqr3(Lmed(:, k), '%.1f'); sprintf('%.2f', median(Lstd(:, k))); ...
        sprintf('%.2f', median(Lrng(:, k)))};
end
latex_table('e5_lengths', {'długość [cm]', '$l_\mathrm{f}$, 3D', '$l_\mathrm{f}$, rzut', ...
    '$l_\mathrm{t}$, 3D', '$l_\mathrm{t}$, rzut'}, rows, 'lcccc');

%% Example cycle: the one with the median duration
[~, n] = min(abs(T - median(T)));
fprintf('Example: subject %d, side %s, T = %.2f s\n', subj(n), side(n), T(n));
pc = 100*tn;
Xn = X(:, :, n);

fig = figure('Units', 'centimeters', 'Position', [2 2 16 12]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
nexttile(1);
plot(pc, Xn);
ylabel('położenie [cm]', 'Interpreter', 'tex'); xlim([0 100]);
legend('$x_\mathrm{k}$', '$y_\mathrm{k}$', '$x_\mathrm{a}$', '$y_\mathrm{a}$', ...
    'Location', 'eastoutside');
title('(a)');
nexttile(3);
plot(pc, alpha(:, n), pc, beta(:, n));
ylabel('kąt [\circ]', 'Interpreter', 'tex'); xlim([0 100]);
xlabel('% cyklu chodu', 'Interpreter', 'tex');
legend('$\alpha$', '$\beta$', 'Location', 'eastoutside');
title('(b)');
nexttile(2, [2 1]);
hold on; axis equal;
plot(Xn(:, 1), Xn(:, 2), 'b-', Xn(:, 3), Xn(:, 4), 'r-');
plot(0, 0, 'ks', 'MarkerFaceColor', 'k');
plot(Xn(1, [1 3]), Xn(1, [2 4]), 'ko', 'MarkerSize', 4);
xlim([min(Xn(:, [1 3]), [], 'all') - 5, max(Xn(:, [1 3]), [], 'all') + 5]);
ylim([min(Xn(:, 4)) - 5, 5]);
xlabel('$x$ [cm]'); ylabel('$y$ [cm]');
legend('(x_k, y_k)', '(x_a, y_a)', 'biodro', 'kontakt pięty', 'Interpreter', 'tex', ...
    'Location', 'southoutside', 'NumColumns', 2);
title('(c)');
save_fig(fig, 'e5_example');

function k = argmin(A)
% Index of the minimum.
[~, k] = min(A);
end
