% E6 animation: real leg motion vs fitted model for the best, median and worst fit (as in E6).
% Hip at the origin, data solid, model dashed. Needs results/cache/e6.mat from e6_real_fit.

root = fileparts(fileparts(which('estimate_params')));
D = load(fullfile(root, 'data', 'processed', 'able_bodied_sagittal.mat'), 'X', 'T', 'tn', 'subj');
C = load(fullfile(root, 'results', 'cache', 'e6.mat'), 'P', 'flags', 'Q');

% same choice of cycles as in e6_real_fit
e = ([C.Q.rmseKnee]' + [C.Q.rmseAnkle]')/2;
e(C.flags <= 0) = NaN;
[~, iBest] = min(e); [~, iWorst] = max(e);
[~, iMed] = min(abs(e - median(e, 'omitnan')));
sel = [iBest, iMed, iWorst];
labels = {'najlepsze', 'medianowe', 'najgorsze'};

figure;
hD = gobjects(1, 3); hM = hD; Xd = cell(1, 3); Xm = Xd;
for j = 1:3
    n = sel(j);
    Xd{j} = D.X(:, :, n);
    Xm{j} = gait_positions(C.P(n, :), D.tn*D.T(n));
    subplot(1, 3, j); hold on; axis equal; grid on;
    xlim([-50 55]); ylim([-95 8]);
    title(sprintf('%s (osoba %d)', labels{j}, D.subj(n)));
    hD(j) = plot(NaN, NaN, 'b-o', 'LineWidth', 2);
    hM(j) = plot(NaN, NaN, 'r--o', 'LineWidth', 2);
end
legend('dane', 'model');

for k = 1:5:numel(D.tn)
    for j = 1:3
        set(hD(j), 'XData', [0 Xd{j}(k, 1) Xd{j}(k, 3)], 'YData', [0 Xd{j}(k, 2) Xd{j}(k, 4)]);
        set(hM(j), 'XData', [0 Xm{j}(k, 1) Xm{j}(k, 3)], 'YData', [0 Xm{j}(k, 2) Xm{j}(k, 4)]);
    end
    sgtitle(sprintf('%.0f%% cyklu chodu', 100*D.tn(k)));
    drawnow;
    pause(0.02);
end
