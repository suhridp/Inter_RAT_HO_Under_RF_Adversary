function [Mg, avail, age_s, sampleMask] = inter_rat_meas_gap(M, t, gapPeriod_s, gapOffset_s, measDelay_s)
% INTER_RAT_MEAS_GAP  E-UTRA inter-RAT measurement-gap + measurement-age model.
% ------------------------------------------------------------------------
% A UE cannot measure an inter-RAT (E-UTRA) carrier while receiving the serving
% NR carrier; it needs MEASUREMENT GAPS (TS 38.133, gap patterns in TS 38.331
% MeasGapConfig). So the LTE target measurement is NOT continuously available:
% it is refreshed once per gap period, becomes usable after a processing delay,
% and is HELD (and ages) between refreshes. This is the mechanism that opens the
% window a target-side (LTE) RF attack exploits, and why an LTE measurement must
% not be treated as instantaneous.
%
% Model: the UE measures the E-UTRA carrier at gap instants
%   tsamp(k) = gapOffset_s + (k-1)*gapPeriod_s ,
% the sample taken at tsamp(k) becomes AVAILABLE at tsamp(k) + measDelay_s, and
% the reported value is held at the most-recently-available sample until the next
% one arrives. Before the first available sample the measurement is unavailable.
%
% Typical patterns (TS 38.133): gap length 6 ms; MGRP 40 ms (pattern id 0) or
% 80 ms (id 1). Defaults below use a 40 ms period / 6 ms processing delay.
%
%   [Mg, avail, age_s, sampleMask] = inter_rat_meas_gap(M, t)
%   [...] = inter_rat_meas_gap(M, t, gapPeriod_s, gapOffset_s, measDelay_s)
%
% M          : [N x C] full-rate E-UTRA measurement trace (dB) — the value the UE
%              WOULD measure at each t if it could measure continuously.
% t          : [N x 1] time vector (s).
% gapPeriod_s: measurement-gap repetition period (default 0.040).
% gapOffset_s: time of the first gap (default 0).
% measDelay_s: processing delay from gap instant to availability (default 0.006).
% Mg         : [N x C] gapped + held (aged) measurement actually available to B2.
% avail      : [N x 1] logical, false before the first available sample.
% age_s      : [N x 1] age of the held measurement (s): t - (time of its gap sample).
% sampleMask : [N x 1] logical, true at the sample index where a fresh value lands.
% ------------------------------------------------------------------------
if nargin < 3 || isempty(gapPeriod_s), gapPeriod_s = 0.040; end
if nargin < 4 || isempty(gapOffset_s), gapOffset_s = 0.000; end
if nargin < 5 || isempty(measDelay_s), measDelay_s = 0.006; end
M = double(M); t = t(:);
[N, C] = size(M);
if size(M,1) ~= numel(t), error('inter_rat_meas_gap:size','M rows must match numel(t)'); end

Mg = nan(N, C); avail = false(N,1); age_s = nan(N,1); sampleMask = false(N,1);

% gap sample instants within the trace
tEnd = t(end);
ks = 0:ceil((tEnd - gapOffset_s)/gapPeriod_s);
tsamp = gapOffset_s + ks*gapPeriod_s;
tsamp = tsamp(tsamp >= t(1) & tsamp <= tEnd);

% index of each gap sample and its availability instant
lastVal = nan(1,C); lastSampleTime = NaN; si = 1;
% precompute, for each gap sample, the measurement value (nearest sample at/just
% before the gap instant) and the time it becomes available
gIdx = arrayfun(@(ts) find(t >= ts, 1, 'first'), tsamp);
gIdx(isempty(gIdx)) = [];
availTime = tsamp + measDelay_s;

for n = 1:N
    % absorb any gap samples that have become available by t(n)
    while si <= numel(tsamp) && availTime(si) <= t(n) + 1e-12
        idx = gIdx(si);
        if ~isempty(idx)
            lastVal = M(idx,:); lastSampleTime = tsamp(si);
        end
        si = si + 1;
        sampleMask(min(idx,N)) = true; %#ok<*AGROW>
    end
    if ~isnan(lastSampleTime)
        Mg(n,:) = lastVal; avail(n) = true; age_s(n) = t(n) - lastSampleTime;
    end
end
end
