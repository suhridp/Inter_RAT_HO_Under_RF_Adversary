%% generate_all_journal_figures_pwd.m
% Generates and saves Figs. 4-10 as vector PDFs and 600-DPI PNGs in pwd
clear; clc; close all;

outDir = pwd;
fprintf('Saving all journal figures to current working directory:\n  %s\n\n', outDir);

set(0, 'DefaultAxesFontName', 'Times New Roman');
set(0, 'DefaultTextFontName', 'Times New Roman');
set(0, 'DefaultAxesFontSize', 8.5);
set(0, 'DefaultLineLineWidth', 1.3);

%% ========================================================================
%  FIG. 4: Analytical RSRP Bias & RTI Validity Bound (Sec. IV-C, exp56, exp94)
%  ========================================================================
fig4 = figure('Units', 'inches', 'Position', [1, 1, 7.1, 2.5]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
JS_dB = -5:0.5:35;
JS_lin = 10.^(JS_dB / 10);
bias_naive = 10 * log10(1 + JS_lin);
bias_sss   = 10 * log10(1 + JS_lin / 127);
bias_crs   = 10 * log10(1 + JS_lin / 400);
bias_coh1  = 20 * log10(1 + sqrt(JS_lin));
bias_coh03 = 10 * log10((1 + 0.3*sqrt(JS_lin)).^2 + ((1 - 0.3^2)*JS_lin)/127);

hold on; grid on; box on;
plot(JS_dB, bias_naive, 'k--', 'DisplayName', 'Naive Power Avg (G = 0 dB)');
plot(JS_dB, bias_coh1,  'r-.', 'DisplayName', 'Coherent Replay (\rho = 1.0)');
plot(JS_dB, bias_coh03, 'm:',  'LineWidth', 1.5, 'DisplayName', 'Partial Replay (\rho = 0.3)');
plot(JS_dB, bias_sss,   'b-',  'LineWidth', 1.6, 'DisplayName', 'NR SSS Corr. (G = 21.0 dB)');
plot(JS_dB, bias_crs,   'Color', [0 0.55 0.45], 'LineWidth', 1.6, 'DisplayName', 'LTE CRS Corr. (G = 26.0 dB)');

yline(2.0, 'k:', 'LineWidth', 1.1, 'HandleVisibility', 'off');
text(-4, 2.8, 'RTI Tolerance \Delta = +2 dB', 'FontSize', 7.5, 'FontWeight', 'bold');
plot(18.8, 2.0, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 5, 'HandleVisibility', 'off');
text(12.2, 4.3, 'Barrage (+18.8 dB)', 'FontSize', 7, 'Color', 'b');
plot(29.0, 8.6, 'rs', 'MarkerFaceColor', 'r', 'MarkerSize', 5, 'HandleVisibility', 'off');
text(20.5, 10.5, 'RE-Conc. (+29.0 dB)', 'FontSize', 7, 'Color', 'r');

xlabel('Per-RE Jammer-to-Signal Ratio, J/S (dB)');
ylabel('Positive RSRP Bias (dB)');
title('(a) Estimator Processing Gain & RTI Bound');
xlim([-5, 35]); ylim([0, 22]);
legend('Location', 'northwest', 'FontSize', 6.8, 'Box', 'on');

nexttile;
inj_bias = [-5, -2, 0, 2, 5];
rlf_def  = [31.2, 34.5, 39.0, 45.5, 59.7];

hold on; grid on; box on;
patch([-2 2 2 -2], [0 0 75 75], [0.85 0.95 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.6, ...
    'DisplayName', 'RTI Valid Region (\pm 2 dB)');
yline(64.0, 'r--', 'LineWidth', 1.3, 'DisplayName', 'Undefended Reactive (64.0%)');
plot(inj_bias, rlf_def, 'b-o', 'MarkerFaceColor', 'b', 'LineWidth', 1.5, ...
    'DisplayName', 'RA-BRAHC Defended');

xlabel('Injected Target RSRP Bias (dB)');
ylabel('Serving-Link Outage (%)');
title('(b) Keystone Sensitivity Sweep (exp56)');
xlim([-5.5, 5.5]); ylim([0, 75]);
legend('Location', 'southeast', 'FontSize', 7, 'Box', 'on');

save_journal_fig(fig4, outDir, 'fig4_rsrp_keystone');

%% ========================================================================
%  FIG. 5: 2x2 Causal Isolation & Stage Decomposition (exp100, exp72)
%  ========================================================================
fig5 = figure('Units', 'inches', 'Position', [1, 1, 7.1, 2.5]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
arms = {'(A) Clean', '(B) Serv-Only', '(C) Targ-Only', '(D) Both-Sust.', '(D) Blind-Duty', '(D+Def) BRAHC'};
means_10 = [0.0, 0.8, 8.1, 23.5, 2.1, 0.8];
ci_low   = [0.0, 0.0, 4.6, 17.3, 0.4, 0.0];
ci_high  = [0.0, 2.1, 12.1, 30.0, 4.2, 2.1];

hold on; grid on; box on;
b = bar(1:6, means_10, 0.58, 'FaceColor', 'flat');
b.CData = [0.30 0.65 0.40;
           0.40 0.60 0.85;
           0.90 0.65 0.25;
           0.82 0.20 0.20;
           0.70 0.50 0.75;
           0.15 0.60 0.30];

errorbar(1:6, means_10, means_10 - ci_low, ci_high - means_10, 'k.', 'LineWidth', 1.1, 'CapSize', 4);
text(3.5, 26.8, 'D - B = +22.7 pp', 'FontSize', 7.5, 'FontWeight', 'bold', 'Color', [0.75 0 0]);

set(gca, 'XTick', 1:6, 'XTickLabel', arms, 'XTickLabelRotation', 20);
ylabel('Population Outage (%)');
title('(a) 2\times2 Causal Isolation (10% EPRE, exp100)');
ylim([0, 35]);

nexttile;
stages_data = [34.2, 65.8, 0.0;
                7.5, 15.0, 77.5];
b2 = bar([1, 2], stages_data, 'stacked', 'BarWidth', 0.48);
b2(1).FaceColor = [0.92 0.65 0.20];
b2(2).FaceColor = [0.82 0.20 0.20];
b2(3).FaceColor = [0.20 0.65 0.35];

grid on; box on;
set(gca, 'XTick', [1, 2], 'XTickLabel', {'Reactive Baseline', 'RA-BRAHC Defended'});
ylabel('Trajectory Share (%)');
title('(b) Handover End-State Breakdown (exp72)');
ylim([0, 108]);
legend({'Target B2 Suppressed', 'Serving Outage (RLF)', 'Escape Success'}, ...
    'Location', 'northoutside', 'Orientation', 'horizontal', 'FontSize', 6.8);

save_journal_fig(fig5, outDir, 'fig5_causal_isolation');

%% ========================================================================
%  FIG. 6: Mobile Adversary Standoff & PFE + ICM Ablation (exp101-exp103)
%  ========================================================================
fig6 = figure('Units', 'inches', 'Position', [1, 1, 7.1, 2.5]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
standoff = [20, 30, 50, 100];
out_t2   = [87.1, 9.5, 1.9, 0.0];
ci_lo_t2 = [83.7, 6.2, 0.5, 0.0];
ci_hi_t2 = [90.0, 13.1, 3.8, 0.4];

hold on; grid on; box on;
errorbar(standoff, out_t2, out_t2 - ci_lo_t2, ci_hi_t2 - out_t2, 'r-o', ...
    'MarkerFaceColor', 'r', 'LineWidth', 1.5, 'DisplayName', 'T2 Victim-Tracking (30 dBm)');
yline(1.0, 'Color', [0.9 0.5 0], 'LineStyle', '--', 'LineWidth', 1.3, ...
    'DisplayName', 'T1 Blind-Roaming (\leq 1.0%, exp101)');

xlabel('Tracker Physical Standoff Distance, d (m)');
ylabel('Population Outage (%)');
title('(a) Mobile Adversary Proximity Effect (exp102)');
xlim([15, 105]); ylim([0, 100]);
legend('Location', 'northeast', 'FontSize', 7);

nexttile;
ablation_labels = {'Undefended', 'Same-Band VTS', 'PFE-Cold + ICM', 'PFE-Warm + ICM'};
ablation_vals   = [86.5, 87.1, 0.0, 0.0];

hold on; grid on; box on;
b3 = bar(1:4, ablation_vals, 0.52, 'FaceColor', 'flat');
b3.CData = [0.82 0.20 0.20;
            0.55 0.55 0.55;
            0.20 0.65 0.35;
            0.10 0.50 0.25];

for idx = 1:4
    text(idx, ablation_vals(idx) + 3.5, sprintf('%.1f%%', ablation_vals(idx)), ...
        'HorizontalAlignment', 'center', 'FontSize', 7.5, 'FontWeight', 'bold');
end

set(gca, 'XTick', 1:4, 'XTickLabel', ablation_labels, 'XTickLabelRotation', 15);
ylabel('Escape-Denial Outage (%)');
title('(b) Defense Ablation at d = 20 m (exp103)');
ylim([0, 105]);

save_journal_fig(fig6, outDir, 'fig6_mobile_defense');

%% ========================================================================
%  FIG. 7: Multi-Architecture P-CHO Structural Demotion (exp85)
%  ========================================================================
fig7 = figure('Units', 'inches', 'Position', [1, 1, 3.5, 2.3]);
arch_names = {'GRU', 'LSTM', 'TCN', 'Transformer', 'Oracle'};
best_gain  = [98.1, 98.1, 97.7, 96.2, 100.0];
worst_gain = [0.0,  0.0,  0.0,  0.0,  0.0];

hold on; grid on; box on;
b4 = bar(1:5, [best_gain; worst_gain]', 'grouped');
b4(1).FaceColor = [0.35 0.60 0.85];
b4(2).FaceColor = [0.82 0.20 0.20];

for idx = 1:5
    text(idx + 0.16, 4.0, '+0.0 pp', 'HorizontalAlignment', 'center', ...
        'FontSize', 6.8, 'FontWeight', 'bold', 'Color', [0.75 0 0]);
end

set(gca, 'XTick', 1:5, 'XTickLabel', arch_names);
ylabel('Handover Success Gain vs. Reactive (pp)');
title('P-CHO Gain Across Architectures (exp85)');
ylim([0, 115]);
legend({'Best-Case Onset (Avoided)', 'Guaranteed Worst-Onset'}, 'Location', 'northwest', 'FontSize', 7);

save_journal_fig(fig7, outDir, 'fig7_pcho_demotion');

%% ========================================================================
%  FIG. 8: 2x2 Ping-Pong Taxonomy & RSG Mitigation (exp51, exp105)
%  ========================================================================
fig8 = figure('Units', 'inches', 'Position', [1, 1, 7.1, 2.5]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
pp_cats = {'Clean', 'Attacked (B2)', 'Defended (RSG+B1)'};
pp_data = [0.0,  0.0,  0.0,  0.0;
           33.1, 2.5,  32.8, 0.7;
           8.6,  0.6,  3.6,  0.2];

b8 = bar(1:3, pp_data, 'stacked', 'BarWidth', 0.5);
b8(1).FaceColor = [0.25 0.45 0.75];
b8(2).FaceColor = [0.55 0.75 0.95];
b8(3).FaceColor = [0.82 0.25 0.25];
b8(4).FaceColor = [0.95 0.65 0.35];

grid on; box on;
set(gca, 'XTick', 1:3, 'XTickLabel', pp_cats);
ylabel('Oscillation Rate (Cycles / UE)');
title('(a) 2\times2 Ping-Pong Taxonomy (exp105)');
ylim([0, 82]);
text(2, 71.5, '69.1 cyc/UE', 'HorizontalAlignment', 'center', 'FontSize', 7.5, 'FontWeight', 'bold');
text(3, 15.5, '13.0 (-81%)', 'HorizontalAlignment', 'center', 'FontSize', 7.5, 'FontWeight', 'bold', 'Color', [0.1 0.5 0.25]);
legend({'Intra-ABA', 'Intra-ABC', 'Inter-ABA', 'Inter-ABC'}, 'Location', 'northwest', 'FontSize', 6.8);

nexttile;
levers = {'B2+MTS1', 'B2+MTS3', 'B2+Hys6', 'B1+MTS1', 'B1+MTS3'};
cyc_vals = [15.47, 5.21, 2.10, 1.80, 0.68];

hold on; grid on; box on;
b8b = bar(1:5, cyc_vals, 0.52, 'FaceColor', 'flat');
b8b.CData = [0.82 0.20 0.20;
             0.88 0.45 0.25;
             0.90 0.65 0.25;
             0.35 0.65 0.85;
             0.15 0.60 0.30];
yline(1.0, 'k--', 'LineWidth', 1.1, 'DisplayName', 'Target Threshold (< 1 cyc/UE)');

set(gca, 'XTick', 1:5, 'XTickLabel', levers, 'XTickLabelRotation', 15);
ylabel('Strict Inter-RAT Ping-Pong (Cycles / UE)');
title('(b) Return Lever Ablation (exp51)');
ylim([0, 18]);

save_journal_fig(fig8, outDir, 'fig8_pingpong_taxonomy');

%% ========================================================================
%  FIG. 9: CID Adaptive Desynchronization & Mobile Localization (exp88, exp104)
%  ========================================================================
fig9 = figure('Units', 'inches', 'Position', [1, 1, 7.1, 2.5]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
G_groups   = [1, 2, 4, 8];
tpr_global = [1.00, 0.00, 0.00, 0.00];
tpr_cohort = [1.00, 1.00, 1.00, 1.00];
fpr_cohort = [0.00, 0.00, 0.00, 0.81];

hold on; grid on; box on;
plot(G_groups, tpr_global, 'r--s', 'MarkerFaceColor', 'r', 'DisplayName', 'Global Pooled CID TPR');
plot(G_groups, tpr_cohort, 'b-o',  'MarkerFaceColor', 'b', 'DisplayName', 'Per-Cohort CID TPR');
plot(G_groups, fpr_cohort, 'm:^',  'MarkerFaceColor', 'm', 'DisplayName', 'Per-Cohort FPR (U < 20 floor)');

xlabel('Number of Staggered Adversary Cohorts, G');
ylabel('Detection / False-Alarm Rate');
title('(a) Desynchronized Attack Trilemma (exp88)');
xticks(G_groups); xlim([0.5, 8.5]); ylim([-0.05, 1.15]);
legend('Location', 'west', 'FontSize', 6.8);

nexttile;
ue_counts = [10, 50, 100, 150, 300, 500];
tpr_mob   = [0, 88, 96, 100, 100, 100];
fpr_cong  = [0, 0,  0,  0,   0,   0];

hold on; grid on; box on;
plot(ue_counts, tpr_mob, 'b-o', 'MarkerFaceColor', 'b', 'LineWidth', 1.5, ...
    'DisplayName', 'Moving Cluster TPR (RMSE 47-58 m)');
plot(ue_counts, fpr_cong, 'g--s', 'MarkerFaceColor', 'g', 'LineWidth', 1.4, ...
    'DisplayName', 'Static Regional Congestion FPR');

xlabel('Concurrent Active UEs in Cluster');
ylabel('Rate (%)');
title('(b) Mobile Emitter Detection Scale (exp104)');
xlim([0, 520]); ylim([-5, 112]);
legend('Location', 'east', 'FontSize', 6.8);

save_journal_fig(fig9, outDir, 'fig9_cid_localization');

%% ========================================================================
%  FIG. 10: Robustness Sweeps — Fading & RLF Re-establishment (exp87, exp90)
%  ========================================================================
fig10 = figure('Units', 'inches', 'Position', [1, 1, 7.1, 2.5]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
serv_jam_pwr = [-80, -74, -68];
rlf_nofade   = [54.0, 91.0, 100.0];
rlf_rician   = [56.2, 92.5, 100.0];
rlf_rayleigh = [59.0, 94.1, 100.0];

hold on; grid on; box on;
plot(serv_jam_pwr, rlf_nofade,   'k-o',  'MarkerFaceColor', 'k', 'DisplayName', 'No Fast Fading (Baseline)');
plot(serv_jam_pwr, rlf_rician,   'b--s', 'MarkerFaceColor', 'b', 'DisplayName', 'Rician (K=6 dB, \Delta \leq 2.2 pp)');
plot(serv_jam_pwr, rlf_rayleigh, 'r:^',  'MarkerFaceColor', 'r', 'DisplayName', 'Rayleigh (\Delta \leq 5.0 pp)');

xlabel('Serving-Link Jammer Power (dBm)');
ylabel('Serving-Link Outage (%)');
title('(a) Multipath Fading Robustness (exp87)');
xticks(serv_jam_pwr); xlim([-82, -66]); ylim([40, 105]);
legend('Location', 'southeast', 'FontSize', 6.8);

nexttile;
jam_sweep = [-80, -74, -68];
qout_m6   = [76.0, 96.0, 100.0];
qout_m8   = [57.0, 91.0, 100.0];
qout_m10  = [33.0, 84.0, 100.0];
true_fail_lo = qout_m8 * (1 - 0.9);

hold on; grid on; box on;
plot(jam_sweep, qout_m6,  'r--^', 'DisplayName', 'Q_{out} = -6 dB');
plot(jam_sweep, qout_m8,  'k-o',  'MarkerFaceColor', 'k', 'DisplayName', 'Q_{out} = -8 dB (Proxy Upper Bound)');
plot(jam_sweep, qout_m10, 'b--v', 'DisplayName', 'Q_{out} = -10 dB');
plot(jam_sweep, true_fail_lo, 'g-.s', 'MarkerFaceColor', 'g', 'DisplayName', 'True Service Failure (p_{reest}=0.9)');

xlabel('Serving-Link Jammer Power (dBm)');
ylabel('Outage / Service Failure (%)');
title('(b) Q_{out} & Re-establishment Bounds (exp90)');
xticks(jam_sweep); xlim([-82, -66]); ylim([0, 108]);
legend('Location', 'southeast', 'FontSize', 6.5);

save_journal_fig(fig10, outDir, 'fig10_robustness_sweeps');

fprintf('\nAll 7 figures (fig4 through fig10) saved in: %s\n', outDir);

%% Local helper function (avoids deal() output argument error)
function save_journal_fig(figHandle, outDir, baseName)
    exportgraphics(figHandle, fullfile(outDir, [baseName '.pdf']), 'ContentType', 'vector');
    exportgraphics(figHandle, fullfile(outDir, [baseName '.png']), 'Resolution', 600);
    fprintf('Saved: %s.pdf and %s.png\n', baseName, baseName);
end