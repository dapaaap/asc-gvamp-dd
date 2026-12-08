% EXP4_MODULATION  Robustness to the constellation offset (bipolar vs. unipolar).
% 16-ASK-0.2 (bipolar) and 16-ASK-1 (unipolar), S=4, Ptx=20 dB.
% Produces: exp_out/fig_modulation.pdf, exp_out/exp4_modulation.csv
clear; clc; close all;

mods = {'16-ASK-0.2', '16-ASK-1'};
common = {'S', 4, 'Ptx', '20', 'Nb', 3, 'save_trace', false};
R = zeros(numel(mods), 6);

for k = 1:numel(mods)
    base = asc_base_args(common{:}, 'm', mods{k});

    fprintf('\n=== EXP4 %s baseline ===\n', mods{k});
    [fn_b, vv] = gvamp(base{:});
    B = load(fullfile('results', vv, fn_b + ".mat"));

    fprintf('\n=== EXP4 %s ASC ===\n', mods{k});
    [fn_a, ~] = gvamp(base{:}, 'asc_on', true, 'asc_tau', 3e-3, 'asc_P', 8, 'asc_Imin', 35);
    A = load(fullfile('results', vv, fn_a + ".mat"));

    R(k, :) = [B.IqYX(1), A.IqYX(1), mean(B.STOPITER_ten(:)), mean(A.STOPITER_ten(:)), ...
        mean(B.STOPTIME_ten(:)), mean(A.STOPTIME_ten(:))];
end

fid = fopen(fullfile('exp_out', 'exp4_modulation.csv'), 'w');
fprintf(fid, 'modulation,rate_base,rate_asc,iter_base,iter_asc,time_base_s,time_asc_s\n');
for k = 1:numel(mods)
    fprintf(fid, '%s,%.4f,%.4f,%.1f,%.1f,%.3f,%.3f\n', mods{k}, R(k, :));
end
fclose(fid);

fs = 8;
fig = figure('Units', 'inches', 'Position', [1, 1, 3.5, 2.2]);
theme(fig, 'light');
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile; hold on; grid on; box on;
bar([R(1, 3), R(2, 3); R(1, 4), R(2, 4)].');
colormap(gca, [0.00 0.30 0.70; 0.80 0.10 0.10]);
set(gca, 'XTick', 1:2, 'XTickLabel', {'ASK-0.2', 'ASK-1'});
ylabel('Iterations');
legend({'Baseline', 'ASC'}, 'Location', 'northwest', 'FontSize', fs - 1);
set(gca, 'FontSize', fs);

nexttile; hold on; grid on; box on;
bar([R(1, 1), R(2, 1); R(1, 2), R(2, 2)].');
colormap(gca, [0.00 0.30 0.70; 0.80 0.10 0.10]);
set(gca, 'XTick', 1:2, 'XTickLabel', {'ASK-0.2', 'ASK-1'});
ylabel('Rate [bpcu]');
ylim([0, 4]);
set(gca, 'FontSize', fs);

exportgraphics(fig, fullfile('exp_out', 'fig_modulation.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile('exp_out', 'fig_modulation.png'), 'Resolution', 300);
fprintf('EXP4 done.\n');

%% ---- Results ----
disp(R);
