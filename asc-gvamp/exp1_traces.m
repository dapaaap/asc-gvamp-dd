% EXP1_TRACES  Convergence traces, baseline vs. ASC (16-ASK-0.2, optical noise).
% Produces: exp_out/fig_nmse_convergence.pdf and exp_out/exp1_summary.txt
clear; clc; close all;

S_ASC = struct('asc_on', true, 'asc_tau', 3e-3, 'asc_P', 8, 'asc_Imin', 35);
common = {'S', 1, 'Ptx', '18', 'Nb', 4, 'save_trace', true};
base = asc_base_args(common{:});

fprintf('\n=== EXP1 baseline ===\n');
[fn_b, vv] = gvamp(base{:});
fprintf('\n=== EXP1 ASC ===\n');
[fn_a, ~] = gvamp(base{:}, 'asc_on', S_ASC.asc_on, 'asc_tau', S_ASC.asc_tau, ...
    'asc_P', S_ASC.asc_P, 'asc_Imin', S_ASC.asc_Imin);

B = load(fullfile('results', vv, fn_b + ".mat"));
A = load(fullfile('results', vv, fn_a + ".mat"));

rate_b = mean_trace(B.RATEVAMP_iter_ten(1, 1, :, 1, :));
rate_a = mean_trace(A.RATEVAMP_iter_ten(1, 1, :, 1, :));
nmse_b = 10 * log10(mean_trace(B.MMSEVAMP_iter_ten(1, 1, :, 1, :)));
nmse_a = 10 * log10(mean_trace(A.MMSEVAMP_iter_ten(1, 1, :, 1, :)));

it_b = mean(B.STOPITER_ten(:));
it_a = mean(A.STOPITER_ten(:));
tm_b = mean(B.STOPTIME_ten(:));
tm_a = mean(A.STOPTIME_ten(:));

fid = fopen(fullfile('exp_out', 'exp1_summary.txt'), 'w');
fprintf(fid, 'EXP1 16-ASK-0.2, pre-PD noise, S=1, Ptx=18 dB, Nb=4\n');
fprintf(fid, 'baseline: rate=%.4f bpcu  stop_iter=%.1f  time=%.3f s\n', B.IqYX(1), it_b, tm_b);
fprintf(fid, 'ASC (tau=%.0e,P=%d,Imin=%d): rate=%.4f bpcu  stop_iter=%.1f  time=%.3f s\n', ...
    S_ASC.asc_tau, S_ASC.asc_P, S_ASC.asc_Imin, A.IqYX(1), it_a, tm_a);
fprintf(fid, 'rate loss = %.2f %%  iteration saving = %.1f %%  time saving = %.1f %%\n', ...
    100 * (B.IqYX(1) - A.IqYX(1)) / B.IqYX(1), 100 * (it_b - it_a) / it_b, 100 * (tm_b - tm_a) / tm_b);
fclose(fid);

%% Figure
fs = 8;
fig = figure('Units', 'inches', 'Position', [1, 1, 3.5, 2.7]);
theme(fig, 'light');
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile; hold on; grid on; box on;
plot(1:numel(rate_b), rate_b, '-', 'Color', [0.00 0.30 0.70], 'LineWidth', 1.2);
plot(1:numel(rate_a), rate_a, '--', 'Color', [0.80 0.10 0.10], 'LineWidth', 1.2);
xline(it_a, ':', 'Color', [0.80 0.10 0.10], 'LineWidth', 1.2);
ylabel('Rate [bpcu]');
xlim([0, ceil(1.2 * max(it_b, it_a))]);
ylim([0, 4]);
legend({'Baseline', 'ASC', 'ASC stop'}, 'Location', 'southeast', 'FontSize', fs - 1);
set(gca, 'FontSize', fs);

ax2 = nexttile; hold on; grid on; box on;
plot(1:numel(nmse_b), nmse_b, '-', 'Color', [0.00 0.30 0.70], 'LineWidth', 1.2);
plot(1:numel(nmse_a), nmse_a, '--', 'Color', [0.80 0.10 0.10], 'LineWidth', 1.2);
xline(it_a, ':', 'Color', [0.80 0.10 0.10], 'LineWidth', 1.2);
xlabel('GVAMP iteration');
ylabel('NMSE [dB]');
xlim([0, ceil(1.2 * max(it_b, it_a))]);
ylim([-30, 0]);
set(gca, 'FontSize', fs);

linkaxes([ax1 ax2], 'x');
exportgraphics(fig, fullfile('exp_out', 'fig_nmse_convergence.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile('exp_out', 'fig_nmse_convergence.png'), 'Resolution', 300);

%% Single-column paper figure (rate only)
fig2 = figure('Units', 'inches', 'Position', [1, 1, 3.5, 1.75]);
theme(fig2, 'light');
hold on; grid on; box on;
plot(1:numel(rate_b), rate_b, '-', 'Color', [0.00 0.30 0.70], 'LineWidth', 1.2);
plot(1:numel(rate_a), rate_a, '--', 'Color', [0.80 0.10 0.10], 'LineWidth', 1.2);
xline(it_a, ':', 'Color', [0.80 0.10 0.10], 'LineWidth', 1.2);
xlabel('GVAMP iteration');
ylabel('Rate [bpcu]');
xlim([0, ceil(1.2 * max(it_b, it_a))]);
ylim([0, 4]);
legend({'Baseline', 'ASC'}, 'Location', 'southeast', 'FontSize', 7);
set(gca, 'FontSize', 8);
exportgraphics(fig2, fullfile('exp_out', 'fig_paper_rate.pdf'), 'ContentType', 'vector');
exportgraphics(fig2, fullfile('exp_out', 'fig_paper_rate.png'), 'Resolution', 300);

save(fullfile('exp_out', 'exp1_traces.mat'), 'rate_b', 'rate_a', 'nmse_b', 'nmse_a', 'it_b', 'it_a');
fprintf('EXP1 done.\n');

function m = mean_trace(T)
%MEAN_TRACE Average block traces, ignoring the zero padding after convergence.
T = squeeze(T).';              % iterations x blocks
for j = 1:size(T, 2)
    last = find(T(:, j) > 0, 1, 'last');
    if ~isempty(last) && last < size(T, 1)
        T(last + 1:end, j) = NaN;
    end
end
m = mean(T, 2, 'omitnan');
end
