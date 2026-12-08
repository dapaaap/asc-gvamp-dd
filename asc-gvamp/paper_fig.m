% PAPER_FIG  Redraw the paper figure (rate convergence only) on a flat canvas
% so it costs less vertical space in the 1-page IEEE layout.
clear; clc; close all;
load(fullfile('exp_out', 'exp1_traces.mat'), 'rate_b', 'rate_a', 'it_b', 'it_a');

fig = figure('Units', 'inches', 'Position', [1, 1, 3.5, 1.15]);
theme(fig, 'light');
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
exportgraphics(fig, fullfile('exp_out', 'fig_paper_rate.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile('exp_out', 'fig_paper_rate.png'), 'Resolution', 300);
fprintf('paper figure done\n');
