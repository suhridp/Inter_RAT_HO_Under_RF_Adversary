%% generate_arch_figures_1to3_pwd.m
% Generates Figs. 1, 2, and 3 programmatically in MATLAB and saves vector PDFs + 600-DPI PNGs in pwd
clear; clc; close all;

outDir = pwd;
fprintf('Saving Figs. 1-3 to current working directory:\n  %s\n\n', outDir);

set(0, 'DefaultAxesFontName', 'Times New Roman');
set(0, 'DefaultTextFontName', 'Times New Roman');

%% ========================================================================
%  FIG. 1: 19-Cell Hexagonal UMi Cluster & Mobile Adversary Overview
%  ========================================================================
fig1 = figure('Units', 'inches', 'Position', [1, 1, 7.1, 3.3], 'Color', 'w');
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- Left Panel: 19-Cell Hexagonal Geometry ---
ax1 = nexttile;
hold(ax1, 'on'); axis(ax1, 'equal'); axis(ax1, 'off');

R = 100 / sqrt(3); % ISD = 200 m -> circumradius R = 200/sqrt(3)
dx = 1.5 * R;
dy = sqrt(3) * R; % = 200 m

axialCoords = [
    0, 0;
    1, 0; 1, -1; 0, -1; -1, 0; -1, 1; 0, 1;
    2, 0; 2, -1; 2, -2; 1, -2; 0, -2; -1, -1; -2, 0; -2, 1; -2, 2; -1, 2; 0, 2; 1, 1
];

ang = (0:60:360) * pi / 180;
for i = 1:size(axialCoords, 1)
    q = axialCoords(i, 1);
    r = axialCoords(i, 2);
    cx = dx * q;
    cy = dy * (r + 0.5 * q);
    patch(ax1, cx + R*cos(ang), cy + R*sin(ang), [0.94 0.96 1.0], ...
        'EdgeColor', [0.25 0.40 0.70], 'LineWidth', 0.8);
    plot(ax1, cx, cy, 'bo', 'MarkerFaceColor', [0.1 0.3 0.75], 'MarkerSize', 4);
end

% Co-sited E-UTRA Macro Overlay Contour (1.8 GHz)
th = linspace(0, 2*pi, 200);
plot(ax1, 460*cos(th), 460*sin(th), '--', 'Color', [0 0.55 0.50], 'LineWidth', 1.2);
plot(ax1, 0, 22, '^', 'MarkerFaceColor', [0 0.55 0.50], 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
text(ax1, 0, -48, {'NR gNB (3.5 GHz)', '+ E-UTRA eNB (1.8 GHz)'}, ...
    'HorizontalAlignment', 'center', 'FontSize', 6.5, 'FontWeight', 'bold', 'Color', [0 0.45 0.40]);

% ISD Dimension Annotation
plot(ax1, [0, dx], [dy, 1.5*dy], 'b-', 'LineWidth', 0.9);
text(ax1, 20, 265, 'ISD = 200 m', 'FontSize', 6.5, 'Color', [0.1 0.25 0.65]);

% T1 Blind-Roaming Emitter (Top Left)
plot(ax1, [-390, -110], [340, 385], '--', 'Color', [0.9 0.5 0], 'LineWidth', 1.2);
patch(ax1, -250 + 75*cos(th), 362 + 75*sin(th), [1.0 0.85 0.65], ...
    'EdgeColor', [0.9 0.5 0], 'LineStyle', ':', 'FaceAlpha', 0.4);
plot(ax1, -250, 362, 's', 'MarkerFaceColor', [0.9 0.5 0], 'MarkerEdgeColor', 'w', 'MarkerSize', 6);
text(ax1, -250, 460, 'T1: Blind-Roaming Emitter', 'HorizontalAlignment', 'center', ...
    'FontSize', 6.5, 'FontWeight', 'bold', 'Color', [0.8 0.4 0]);
text(ax1, -250, 250, {'Rare escape-window', 'overlap (\leq 1% outage)'}, ...
    'HorizontalAlignment', 'center', 'FontSize', 6, 'Color', [0.75 0.38 0]);

% T2 Victim-Tracking Trajectory (Bottom Right)
t_traj = linspace(0, 1, 50);
ue_x = 80 + 340 * t_traj;
ue_y = -240 + 25 * sin(2*pi*t_traj) - 40 * t_traj;
trk_x = ue_x - 20;
trk_y = ue_y - 85;

plot(ax1, ue_x, ue_y, 'k-', 'LineWidth', 1.4);
plot(ax1, trk_x, trk_y, 'r--', 'LineWidth', 1.2);

idx_pt = 32;
vx = ue_x(idx_pt); vy = ue_y(idx_pt);
jx = trk_x(idx_pt); jy = trk_y(idx_pt);

% Finite Path-Loss Footprint Circle
patch(ax1, jx + 120*cos(th), jy + 120*sin(th), [1.0 0.8 0.8], ...
    'EdgeColor', [0.8 0.15 0.15], 'LineWidth', 0.9, 'FaceAlpha', 0.35);
plot(ax1, vx, vy, 'ko', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', 'MarkerSize', 5.5);
plot(ax1, jx, jy, 'rs', 'MarkerFaceColor', [0.82 0.15 0.15], 'MarkerEdgeColor', 'w', 'MarkerSize', 6);

% Links & Standoff Arrow
plot(ax1, [jx, vx], [jy, vy], 'k:', 'LineWidth', 0.9);
text(ax1, jx - 22, 0.5*(jy + vy), 'd', 'FontSize', 6.5, 'FontWeight', 'bold');
plot(ax1, [dx, vx], [-0.5*dy, vy], 'b-', 'LineWidth', 1.0); % Serving NR
plot(ax1, [0, vx], [22, vy], '--', 'Color', [0 0.55 0.50], 'LineWidth', 1.0); % Target LTE
plot(ax1, [2*dx, vx], [-dy, vy], '-', 'Color', [0.15 0.65 0.25], 'LineWidth', 1.3); % PFE Escape

text(ax1, vx + 15, vy + 28, 'Victim UE', 'FontSize', 6.5, 'FontWeight', 'bold');
text(ax1, 2*dx - 15, -dy + 35, 'PFE Escape', 'FontSize', 6.5, 'FontWeight', 'bold', 'Color', [0.1 0.55 0.2]);
text(ax1, 240, -485, {'T2: Victim-Tracking Emitter', 'P_v(t) = EIRP - PL_{UMi}(d)'}, ...
    'HorizontalAlignment', 'center', 'FontSize', 6.5, 'FontWeight', 'bold', 'Color', [0.75 0.1 0.1]);

xlim(ax1, [-490, 490]); ylim(ax1, [-530, 510]);
title(ax1, '(a) 19-Cell UMi Cluster & Mobile Threat Geometry', 'FontSize', 8.5);

% --- Right Panel: Structured Summary Cards ---
ax2 = nexttile;
hold(ax2, 'on'); axis(ax2, 'off');
xlim(ax2, [0, 10]); ylim(ax2, [0, 10]);

draw_card(ax2, [0.2, 6.7, 9.6, 3.0], [1.0 0.96 0.96], [0.80 0.15 0.15], ...
    '1. Two-Band Mobility Escape Denial (T2 Adversary)', { ...
    '\bullet A0 Knowledge: Reads public PSS/SSS & MIB/SIB1 only; no RRC credentials.', ...
    '\bullet M1 (3.5 GHz NR): Depresses RS-SINR while RSRP stays within \pm2 dB (G_{SSS}=21 dB).', ...
    '\bullet M2 (1.8 GHz LTE): Suppresses B2 in 80 ms gaps or corrupts RACH in T304.', ...
    '\bullet Kinematic Evasion: Co-moves at d = 20 m (87.1% outage), avoiding static localization.'});

draw_card(ax2, [0.2, 3.6, 9.6, 2.7], [0.96 0.96 0.97], [0.45 0.45 0.50], ...
    '2. Why Standard & AI Predictors Fail', { ...
    '\bullet Same-Band VTS Fails: Co-located tracker jams all co-channel targets (87.1% \rightarrow 87.1%).', ...
    '\bullet P-CHO Structural Demotion: Hiding prep latency shifts rather than shrinks the', ...
    '  vulnerable window (+0.0 pp worst-onset gain across GRU, LSTM, TCN, Transformer).'});

draw_card(ax2, [0.2, 0.3, 9.6, 2.9], [0.95 0.99 0.95], [0.15 0.60 0.25], ...
    '3. Proposed RA-BRAHC + PFE + CID Architecture', { ...
    '\bullet ICM (\approx 100 ms): Flags RSRP-healthy / SINR-collapsed divergence.', ...
    '\bullet PFE Escape: Warm handover outside two-band footprint (86.5% \rightarrow 0.0% outage).', ...
    '\bullet Network CID: Tracks moving compact flagged clusters (100% TPR; 0% congestion FPR).'});

title(ax2, '(b) Threat, Demotion & Defense Summary', 'FontSize', 8.5);
save_journal_fig(fig1, outDir, 'fig1_sys_threat_overview');

%% ========================================================================
%  FIG. 2: End-to-End Measurement, Controller & Defense Pipeline
%  ========================================================================
fig2 = figure('Units', 'inches', 'Position', [1, 1, 7.1, 3.1], 'Color', 'w');
ax = axes(fig2); hold(ax, 'on'); axis(ax, 'off');
xlim(ax, [0, 15]); ylim(ax, [0, 7.2]);

% Column 1: PHY & L3
draw_card(ax, [0.2, 4.9, 3.6, 2.0], [0.94 0.96 1.0], [0.20 0.40 0.75], ...
    'PHY Reference Signals', { ...
    'NR: 127 SSS REs (3.5 GHz)', ...
    'LTE: 400 CRS REs (1.8 GHz)', ...
    'Measured in 80 ms Gaps'});

draw_card(ax, [0.2, 2.6, 3.6, 1.8], [1.0 0.95 0.95], [0.80 0.15 0.15], ...
    'Two-Band RF Emitter (T2)', { ...
    'Flat-PSD Barrage P_v(t)', ...
    'RS-SINR collapses; RSRP \pm2 dB'});

draw_card(ax, [0.2, 0.3, 3.6, 1.8], [0.94 0.96 1.0], [0.20 0.40 0.75], ...
    'TS 38.331 L3 Filter', { ...
    'a_{eff} = 0.1294 (T_s = 40 ms)', ...
    'x_t = [R_{NR}, R_{LTE}, S_{NR}, S_{LTE}]^T'});

% Column 2: Three Decision Policies
rectangle(ax, 'Position', [4.4, 0.2, 4.6, 6.8], 'EdgeColor', [0.5 0.5 0.5], ...
    'LineStyle', '--', 'LineWidth', 0.9, 'Curvature', 0.03);
text(ax, 6.7, 7.05, 'Control-Plane Decision Policies', 'HorizontalAlignment', 'center', ...
    'FontSize', 7.5, 'FontWeight', 'bold', 'BackgroundColor', 'w');

draw_card(ax, [4.6, 4.8, 4.2, 1.9], [0.96 0.96 0.97], [0.40 0.40 0.45], ...
    '1. Reactive (TS 38.331 B2)', { ...
    'TTT = 0.32 s \rightarrow Prep \rightarrow T304.', ...
    'Vuln.: M1 early exit; M2 suppressed.'});

draw_card(ax, [4.6, 2.6, 4.2, 1.9], [0.96 0.96 0.97], [0.40 0.40 0.45], ...
    '2. P-CHO (Forecast-Gated)', { ...
    'Forecaster prepares early; live B2 gates.', ...
    'Result: +0.0 pp worst-onset gain.'});

draw_card(ax, [4.6, 0.4, 4.2, 1.9], [0.96 0.96 0.97], [0.40 0.40 0.45], ...
    '3. Pure Predictive (Forecast)', { ...
    'Forecast steps 1-9 + GATE (m^*=2).', ...
    'Vuln.: +15.5 pp excess on bursts.'});

% Column 3: Proposed Defense
rectangle(ax, 'Position', [9.6, 0.2, 5.2, 6.8], 'EdgeColor', [0.15 0.60 0.25], ...
    'LineStyle', '--', 'LineWidth', 0.9, 'Curvature', 0.03);
text(ax, 12.2, 7.05, 'Proposed RA-BRAHC + PFE + CID', 'HorizontalAlignment', 'center', ...
    'FontSize', 7.5, 'FontWeight', 'bold', 'Color', [0.1 0.5 0.2], 'BackgroundColor', 'w');

draw_card(ax, [9.8, 4.7, 2.3, 2.0], [0.94 0.99 0.94], [0.15 0.60 0.25], ...
    'RTI + ICM', { ...
    'RTI: RSRP-B2', ...
    'ICM: 100 ms flag'});

draw_card(ax, [12.3, 4.7, 2.3, 2.0], [0.94 0.99 0.94], [0.15 0.60 0.25], ...
    'PFE Escape', { ...
    'Out-of-band HO', ...
    'Outage: 0.0%'});

draw_card(ax, [9.8, 2.5, 4.8, 1.9], [0.94 0.99 0.94], [0.15 0.60 0.25], ...
    'RSG + EPH Hold', { ...
    'Absolute Event B1 return + 3 s MTS + 6 dB A3 Hys.', ...
    'Cuts total intra/inter-RAT ping-pong by 81%.'});

draw_card(ax, [9.8, 0.4, 4.8, 1.9], [0.93 0.98 0.98], [0.0 0.50 0.50], ...
    'Network-Level CID (gNB / SON MDT)', { ...
    'Per-cohort synchrony (U \geq 20) + moving centroid.', ...
    '100% TPR at \geq 150 UEs; 0% congestion FPR.'});

% Arrows
quiver(ax, 2.0, 4.4, 0, 0.45, 0, 'r', 'LineWidth', 1.1, 'MaxHeadSize', 0.5);
plot(ax, [3.8, 4.1, 4.1, 3.8], [5.9, 5.9, 1.2, 1.2], 'b-', 'LineWidth', 1.0);
quiver(ax, 4.1, 1.2, -0.25, 0, 0, 'b', 'LineWidth', 1.0, 'MaxHeadSize', 0.6);

% L3 to Policies
plot(ax, [3.8, 4.3, 4.3], [1.2, 1.2, 5.75], 'k-', 'LineWidth', 1.0);
quiver(ax, 4.3, 5.75, 0.28, 0, 0, 'k', 'LineWidth', 1.0, 'MaxHeadSize', 0.5);
quiver(ax, 4.3, 3.55, 0.28, 0, 0, 'k', 'LineWidth', 1.0, 'MaxHeadSize', 0.5);
quiver(ax, 4.3, 1.35, 0.28, 0, 0, 'k', 'LineWidth', 1.0, 'MaxHeadSize', 0.5);

% L3 to Defense
plot(ax, [2.0, 2.0, 9.3, 9.3], [0.3, 0.08, 0.08, 5.7], 'Color', [0.15 0.60 0.25], 'LineWidth', 1.1);
quiver(ax, 9.3, 5.7, 0.45, 0, 0, 'Color', [0.15 0.60 0.25], 'LineWidth', 1.1, 'MaxHeadSize', 0.5);
quiver(ax, 12.1, 5.7, 0.18, 0, 0, 'Color', [0.15 0.60 0.25], 'LineWidth', 1.1, 'MaxHeadSize', 0.5);

save_journal_fig(fig2, outDir, 'fig2_pipeline_arch');

%% ========================================================================
%  FIG. 3: Temporal Attack & Escape-Denial Timeline
%  ========================================================================
fig3 = figure('Units', 'inches', 'Position', [1, 1, 7.1, 2.8], 'Color', 'w');
ax3 = axes(fig3); hold(ax3, 'on'); axis(ax3, 'off');
xlim(ax3, [-3.2, 14.2]); ylim(ax3, [-0.5, 5.2]);

% Vertical Reference Lines
xMarkers = [2.2, 4.4, 7.8, 12.8];
xLabels  = {'t_0 (B2 Cross)', 't_0 + TTT (0.32 s)', 'Serving < Q_{out}', 'T310 Expiry (+1.0 s)'};
for m = 1:4
    col = [0.45 0.45 0.45];
    if m >= 3, col = [0.75 0.15 0.15]; end
    plot(ax3, [xMarkers(m), xMarkers(m)], [0.1, 4.9], '--', 'Color', col, 'LineWidth', 0.8);
    text(ax3, xMarkers(m), -0.15, xLabels{m}, 'HorizontalAlignment', 'center', ...
        'FontSize', 6.5, 'FontWeight', 'bold', 'Color', col);
end

% Row (a): Clean Baseline
yA = 4.3;
text(ax3, -3.1, yA, {'(a) Clean Baseline', '(No Interference)'}, 'FontSize', 7, 'FontWeight', 'bold');
quiver(ax3, 0.2, yA, 13.5, 0, 0, 'k', 'LineWidth', 0.9, 'MaxHeadSize', 0.03);
draw_bar(ax3, 2.2, yA, 2.2, 0.42, [0.85 0.90 1.0], [0.2 0.4 0.75], 'TTT (0.32 s)');
draw_bar(ax3, 4.4, yA, 1.5, 0.42, [0.85 0.97 1.0], [0.0 0.5 0.65], 'N26 Prep');
draw_bar(ax3, 5.9, yA, 1.3, 0.42, [0.85 0.98 0.90], [0.1 0.55 0.3], 'RACH (T304)');
plot(ax3, 7.3, yA, 'o', 'MarkerFaceColor', [0.15 0.65 0.25], 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
text(ax3, 7.55, yA, 'HO Complete (Success)', 'FontSize', 6.8, 'FontWeight', 'bold', 'Color', [0.1 0.55 0.2]);

% Row (b): Reactive & P-CHO Under M2 Escape Denial
yB = 3.0;
text(ax3, -3.1, yB, {'(b) Reactive / P-CHO', '(Two-Band M2 Attack)'}, 'FontSize', 7, 'FontWeight', 'bold', 'Color', [0.75 0.1 0.1]);
quiver(ax3, 0.2, yB, 13.5, 0, 0, 'k', 'LineWidth', 0.9, 'MaxHeadSize', 0.03);
rectangle(ax3, 'Position', [1.8, yB - 0.28, 11.2, 0.56], 'FaceColor', [1.0 0.90 0.90], ...
    'EdgeColor', [0.8 0.15 0.15], 'LineStyle', '--', 'LineWidth', 0.8);
draw_bar(ax3, 2.2, yB, 3.6, 0.42, [1.0 0.92 0.80], [0.85 0.45 0.0], 'Target B2 Suppressed (80 ms Gaps)');
draw_bar(ax3, 5.9, yB, 1.7, 0.42, [1.0 0.82 0.82], [0.8 0.15 0.15], 'RACH Fail');
draw_bar(ax3, 7.8, yB, 4.8, 0.42, [1.0 0.75 0.75], [0.8 0.1 0.1], 'Trapped on NR (T310 = 1.0 s)');
text(ax3, 12.8, yB, ' RLF / Outage ', 'BackgroundColor', [0.8 0.1 0.1], 'Color', 'w', ...
    'FontSize', 6.5, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');

% Row (c): Pure Predictive Under Intermittent Burst
yC = 1.75;
text(ax3, -3.1, yC, {'(c) Pure Predictive', '(Intermittent M1 Burst)'}, 'FontSize', 7, 'FontWeight', 'bold', 'Color', [0.8 0.4 0]);
quiver(ax3, 0.2, yC, 13.5, 0, 0, 'k', 'LineWidth', 0.9, 'MaxHeadSize', 0.03);
draw_bar(ax3, 0.6, yC, 1.3, 0.42, [1.0 0.95 0.78], [0.85 0.5 0], 'Burst + GATE');
text(ax3, 2.6, yC, ' Premature HO (+15.5 pp) ', 'BackgroundColor', [0.85 0.45 0], 'Color', 'w', ...
    'FontSize', 6.5, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
text(ax3, 4.3, yC, 'Abandons usable NR link before true B2 crossing', 'FontSize', 6.5, 'Color', [0.35 0.35 0.35]);

% Row (d): Proposed RA-BRAHC + PFE Rescue
yD = 0.6;
text(ax3, -3.1, yD, {'(d) RA-BRAHC + PFE', '(Proposed Defense)'}, 'FontSize', 7, 'FontWeight', 'bold', 'Color', [0.1 0.5 0.2]);
quiver(ax3, 0.2, yD, 13.5, 0, 0, 'k', 'LineWidth', 0.9, 'MaxHeadSize', 0.03);
rectangle(ax3, 'Position', [1.8, yD - 0.28, 11.2, 0.56], 'FaceColor', [1.0 0.94 0.94], ...
    'EdgeColor', [0.85 0.4 0.4], 'LineStyle', ':', 'LineWidth', 0.7);
draw_bar(ax3, 2.2, yD, 1.3, 0.42, [0.88 0.98 0.88], [0.15 0.6 0.25], 'ICM (100 ms)');
draw_bar(ax3, 3.6, yD, 2.3, 0.42, [0.80 0.96 0.82], [0.1 0.55 0.2], 'PFE Warm Escape');
plot(ax3, 6.05, yD, 'o', 'MarkerFaceColor', [0.15 0.65 0.25], 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
text(ax3, 6.3, yD, 'Out-of-Band HO Complete (0.0% Outage; Beats T310 by > 0.6 s)', ...
    'FontSize', 6.8, 'FontWeight', 'bold', 'Color', [0.1 0.5 0.2]);

save_journal_fig(fig3, outDir, 'fig3_temporal_timeline');

fprintf('\nAll 3 architectural/temporal figures (fig1 through fig3) saved in: %s\n', outDir);

%% ========================================================================
%  HELPER FUNCTIONS
%  ========================================================================
function draw_card(ax, pos, bgCol, edgeCol, headerStr, bodyLines)
    rectangle(ax, 'Position', pos, 'FaceColor', bgCol, 'EdgeColor', edgeCol, ...
        'LineWidth', 0.9, 'Curvature', 0.06);
    x0 = pos(1) + 0.18;
    yTop = pos(2) + pos(4) - 0.32;
    text(ax, x0, yTop, headerStr, 'FontSize', 6.8, 'FontWeight', 'bold', 'Color', edgeCol);
    lineStep = (pos(4) - 0.55) / max(numel(bodyLines), 1);
    for k = 1:numel(bodyLines)
        text(ax, x0, yTop - k * lineStep, bodyLines{k}, 'FontSize', 5.8, 'Color', [0.15 0.15 0.15]);
    end
end

function draw_bar(ax, xStart, yMid, width, height, bgCol, edgeCol, labelStr)
    rectangle(ax, 'Position', [xStart, yMid - height/2, width, height], ...
        'FaceColor', bgCol, 'EdgeColor', edgeCol, 'LineWidth', 0.8, 'Curvature', 0.08);
    text(ax, xStart + width/2, yMid, labelStr, 'HorizontalAlignment', 'center', ...
        'FontSize', 6.0, 'FontWeight', 'bold', 'Color', edgeCol);
end

function save_journal_fig(figHandle, outDir, baseName)
    exportgraphics(figHandle, fullfile(outDir, [baseName '.pdf']), 'ContentType', 'vector');
    exportgraphics(figHandle, fullfile(outDir, [baseName '.png']), 'Resolution', 600);
    fprintf('Saved: %s.pdf and %s.png\n', baseName, baseName);
end