% EXP2_REPEATED  Rate / SER / NMSE / iterations / runtime vs. SNR.
% Six independent blocks per SNR point act as repeated experiments (mean +- std).
% Produces: exp_out/fig_rate_iterations_S1.pdf, exp_out/exp2_stats_S1.csv
clear; clc; close all;

S_ASC = struct('asc_tau', 3e-3, 'asc_P', 8, 'asc_Imin', 35);
common = {'S', 1, 'Ptx', '6:6:24', 'Nb', 6, 'save_trace', false};
base = asc_base_args(common{:});

fprintf('\n=== EXP2 baseline ===\n');
[fn_b, vv] = gvamp(base{:});
fprintf('\n=== EXP2 ASC ===\n');
[fn_a, ~] = gvamp(base{:}, 'asc_on', true, 'asc_tau', S_ASC.asc_tau, ...
    'asc_P', S_ASC.asc_P, 'asc_Imin', S_ASC.asc_Imin);

B = load(fullfile('results', vv, fn_b + ".mat"));
A = load(fullfile('results', vv, fn_a + ".mat"));

[snr, mB, sB] = block_stats(B);
[~,   mA, sA] = block_stats(A);

fid = fopen(fullfile('exp_out', 'exp2_stats_S1.csv'), 'w');
fprintf(fid, ['SNR_dB,rate_base_mean,rate_base_std,rate_asc_mean,rate_asc_std,' ...
    'ser_base,ser_asc,nmse_base_dB,nmse_asc_dB,iter_base,iter_asc,time_base_s,time_asc_s\n']);
for i = 1:numel(snr)
    fprintf(fid, '%.2f,%.4f,%.4f,%.4f,%.4f,%.5f,%.5f,%.2f,%.2f,%.1f,%.1f,%.3f,%.3f\n', ...
        snr(i), mB.rate(i), sB.rate(i), mA.rate(i), sA.rate(i), ...
        mB.ser(i), mA.ser(i), mB.nmse(i), mA.nmse(i), ...
        mB.iter(i), mA.iter(i), mB.time(i), mA.time(i));
end
fclose(fid);
fprintf('Mean iteration saving: %.1f %% | mean rate change: %+.2f %%\n', ...
    100 * mean((mB.iter - mA.iter) ./ mB.iter), ...
    100 * mean((mA.rate - mB.rate) ./ mB.rate));

%% Figure
fs = 8;
fig = figure('Units', 'inches', 'Position', [1, 1, 3.5, 2.7]);
theme(fig, 'light');
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile; hold on; grid on; box on;
errorbar(snr, mB.rate, sB.rate, '-o', 'Color', [0.00 0.30 0.70], ...
    'MarkerFaceColor', [0.00 0.30 0.70], 'MarkerSize', 3, 'LineWidth', 1.1);
errorbar(snr, mA.rate, sA.rate, '--s', 'Color', [0.80 0.10 0.10], ...
    'MarkerFaceColor', [0.80 0.10 0.10], 'MarkerSize', 3, 'LineWidth', 1.1);
ylabel('Rate [bpcu]');
xlim([min(snr) - 2, max(snr) + 2]);
ylim([0, 4]);
legend({'Baseline', 'ASC'}, 'Location', 'northwest', 'FontSize', fs - 1);
set(gca, 'FontSize', fs);

nexttile; hold on; grid on; box on;
bar(snr, [mB.iter(:), mA.iter(:)], 0.8);
colormap(gca, [0.00 0.30 0.70; 0.80 0.10 0.10]);
ylabel('Iterations');
xlabel('SNR [dB]');
xlim([min(snr) - 2, max(snr) + 2]);
legend({'Baseline', 'ASC'}, 'Location', 'northwest', 'FontSize', fs - 1);
set(gca, 'FontSize', fs);

exportgraphics(fig, fullfile('exp_out', 'fig_rate_iterations_S1.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile('exp_out', 'fig_rate_iterations_S1.png'), 'Resolution', 300);
fprintf('EXP2 done.\n');

function [snr, m, s] = block_stats(R)
%BLOCK_STATS Per-block metrics (sum over SIC stages for rate, mean otherwise).
snr = R.SNRdB(:).';
rate = squeeze(mean(R.IqYX_ten, 1));           % SNR x blocks (repo definition: mean over SIC stages)
ser  = squeeze(mean(R.SER_ten, 1));
nmse = 10 * log10(squeeze(mean(R.MMSEVAMP_ten, 1)));
iter = squeeze(mean(R.STOPITER_ten, 1));
time = squeeze(sum(R.STOPTIME_ten, 1));

m.rate = mean(rate, 2).';  s.rate = std(rate, 0, 2).';
m.ser  = mean(ser, 2).';   s.ser  = std(ser, 0, 2).';
m.nmse = mean(nmse, 2).';  s.nmse = std(nmse, 0, 2).';
m.iter = mean(iter, 2).';  s.iter = std(iter, 0, 2).';
m.time = mean(time, 2).';  s.time = std(time, 0, 2).';
end
