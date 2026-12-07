function out = b2_mobility_state_machine(cfg, filtered)
% B2_MOBILITY_STATE_MACHINE  (canonical_project_v2, audit row 18 / D-14)
% -------------------------------------------------------------------------
% Reactive NR -> E-UTRA mobility on configured, L3-filtered B2 measurements.
%
% Events (first occurrence only; NaN = did not occur):
%   B2_ENTRY            first sample of the TTT run that succeeds
%   MEASUREMENT_REPORT  entering condition held on every sample of
%                       [entry, entry + TTT]                       [S] TS 38.331
%   NETWORK_DECISION    report + cfg.mobility.networkDecisionDelay_s  [A]
%   MOBILITY_COMMAND    = decision (MobilityFromNRCommand sent)     [A]
%   TARGET_ACCESS       command + cfg.mobility.targetAccessDelay_s    [A]
%
% There is no radio-link-failure or handover-failure model, so the last
% event is TARGET_ACCESS, never "HO complete" (audit D-14).
%
%   out = b2_mobility_state_machine(cfg, filteredEnv)
% -------------------------------------------------------------------------

t = filtered.time_s(:);
dt = cfg.simTime.dt_s;
cond = b2_entry_condition(cfg, filtered); % V4 quantity-aware selection (RSRP baseline)
nTTT = round(cfg.mobility.ttt_s / dt);

% First n such that cond(n-nTTT : n) are all true
runLen = zeros(numel(cond),1);
for n = 1:numel(cond)
    if cond(n)
        if n > 1, runLen(n) = runLen(n-1) + 1; else, runLen(n) = 1; end
    end
end
reportIdx = find(runLen >= nTTT + 1, 1, 'first');

out = struct();
out.mode = 'reactive';
out.b2Condition = cond;
out.ttt_samples = nTTT;
out.events = emptyEvents();
out.decisionTime_s = NaN;
if isempty(reportIdx)
    out.status = 'NO_REPORT';
    return;
end

entryIdx = reportIdx - nTTT;
dDec = round(cfg.mobility.networkDecisionDelay_s / dt);
dAcc = round(cfg.mobility.targetAccessDelay_s / dt);
decIdx = reportIdx + dDec;
accIdx = decIdx + dAcc;

out.events.B2_ENTRY = t(entryIdx);
out.events.MEASUREMENT_REPORT = t(reportIdx);
out.status = 'REPORT';
if decIdx <= numel(t)
    out.events.NETWORK_DECISION = t(decIdx);
    out.events.MOBILITY_COMMAND = t(decIdx);
    out.status = 'COMMAND';
end
if accIdx <= numel(t)
    out.events.TARGET_ACCESS = t(accIdx);
    out.status = 'TARGET_ACCESS';
end
out.decisionTime_s = out.events.NETWORK_DECISION;   % common endpoint with predictive path
end

function e = emptyEvents()
e = struct('B2_ENTRY', NaN, 'MEASUREMENT_REPORT', NaN, 'NETWORK_DECISION', NaN, ...
    'MOBILITY_COMMAND', NaN, 'TARGET_ACCESS', NaN);
end
