% EXP3_SENSITIVITY  Sweep of the three ASC parameters (tau, P, Imin).
% Produces: exp_out/fig_sensitivity.pdf, exp_out/exp3_sensitivity.csv
clear; clc; close all;

common = {'S', 2, 'Ptx', '20', 'Nb', 3, 'save_trace', false};
base = asc_base_args(common{:});

fprintf('\n=== EXP3 baseline ===\n');
[fn_b, vv] = gvamp(base{:});
B = load(fullfile('results', vv, fn_b + ".mat"));
[it0, tm0, rt0] = summarize(B);

cases = {};
for tau = [3e-2, 1e-2, 3e-3, 1e-3, 3e-4]
    cases(end + 1, :) = {sprintf('tau=%.0e', tau), tau, 8, 35}; %#ok<SAGROW>
end
for P = [2, 4, 8, 16]
    cases(end + 1, :) = {sprintf('P=%d', P), 3e-3, P, 35}; %#ok<SAGROW>
end
for Imin = [10, 20, 35, 50]
    cases(end + 1, :) = {sprintf('Imin=%d', Imin), 3e-3, 8, Imin}; %#ok<SAGROW>
end

R = zeros(size(cases, 1), 5);
for c = 1:size(cases, 1)
    fprintf('\n=== EXP3 %s ===\n', cases{c, 1});
    [fn, ~] = gvamp(base{:}, 'asc_on', true, 'asc_tau', cases{c, 2}, ...
        'asc_P', cases{c, 3}, 'asc_Imin', cases{c, 4});
    S = load(fullfile('results', vv, fn + ".mat"));
    [it, tm, rt] = summarize(S);
    R(c, :) = [it, tm, rt, 100 * (rt0 - rt) / rt0, 100 * (it0 - it) / it0];
end

fid = fopen(fullfile('exp_out', 'exp3_sensitivity.csv'), 'w');
fprintf(fid, 'case,iterations,time_s,rate_bpcu,rate_loss_pct,iter_saving_pct\n');
fprintf(fid, 'baseline,%.1f,%.3f,%.4f,0,0\n', it0, tm0, rt0);
for c = 1:size(cases, 1)
    fprintf(fid, '%s,%.1f,%.3f,%.4f,%.2f,%.1f\n', cases{c, 1}, R(c, 1), R(c, 2), R(c, 3), R(c, 4), R(c, 5));
end
fclose(fid);

%% Trade-off figure: rate loss vs. iteration saving
fs = 8;
fig = figure('Units', 'inches', 'Position', [1, 1, 3.5, 2.3]);
theme(fig, 'light');
hold on; grid on; box on;
scatter(R(:, 5), R(:, 4), 22, [0.00 0.30 0.70], 'filled');
for c = 1:size(cases, 1)
    text(R(c, 5) + 1.0, R(c, 4), cases{c, 1}, 'FontSize', fs - 2, 'Interpreter', 'none');
end
xlabel('Iteration saving [%]');
ylabel('Rate loss [%]');
xlim([0, 85]);
ylim([-1, 30]);
set(gca, 'FontSize', fs);
exportgraphics(fig, fullfile('exp_out', 'fig_sensitivity.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile('exp_out', 'fig_sensitivity.png'), 'Resolution', 300);
fprintf('EXP3 done.\n');

function [it, tm, rt] = summarize(S)
it = mean(S.STOPITER_ten(:));
tm = mean(S.STOPTIME_ten(:));
rt = S.IqYX(1);
end
