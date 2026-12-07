function HO = inter_rat_ho_procedure(t, servSINR, lteSINR, tTrigger, params)
% INTER_RAT_HO_PROCEDURE  Architecture-aware NR->E-UTRA inter-RAT handover
% procedure state machine with end-to-end timing decomposition (changes C5, C5').
% ------------------------------------------------------------------------
% Models the stages after Event B2 is reported, per TS 38.300 Rel-19 (9.3.1 within
% 5GC, 9.3.2 from 5GC to EPC), TS 23.501 (N26), at SYSTEM LEVEL. Three architectures
% selected by params.architectureMode:
%   'A1' : NR gNB -> LTE ng-eNB within 5GC, Xn-based HO. In-sequence/lossless
%          *capable* (TS 38.300 9.3.1) -- modelled as sequenceContinuity=true;
%          interruption is still computed, not assumed zero.
%   'B1' : NR gNB -> LTE eNB, 5GC->EPC, N26 AVAILABLE -> inter-system HO with
%          AMF-MME context transfer (+T_n26). Lossless NOT supported
%          (sequenceContinuity=false).
%   'B2' : NR gNB -> LTE eNB, 5GC->EPC, N26 UNAVAILABLE -> REDIRECTION (RRCRelease
%          with redirectedCarrierInfo). No target preparation/context transfer;
%          connectionless re-access (+T_redirect). Scored as outcome 'REDIRECT',
%          NEVER counted as a completed handover.
%
% Stages (A1/B1):
%   report @tTrigger -> decision(+T_decision) -> prep(+T_prep [+T_n26 for B1])
%   -> [admission: target viable?] -> command(+T_cmd; UE leaves NR, T304 starts)
%   -> access (LTE RACH; succeeds when LTE SINR sustains >= accessSINR for
%      accessDwell, within T304) -> complete(+T_complete).
% Stage (B2): report -> decision -> redirect command(+T_cmd) -> connectionless
%   re-access within (T304 + T_redirect).
%
% Outcomes: SUCCESS (A1/B1 completed HO) | REDIRECT (B2 completed via redirection) |
%   PREP_REJECT (target admission rejected) | HOF (T304/redirect window expired in
%   access) | RLF (serving NR below Qout for T310 before command, or no NR fallback
%   after failure) | NOTRIG (no B2).
%
% PROVENANCE (see HO.tags): [S] standardized value, [C] controlled study choice,
%   [A] modelling abstraction. The decision/prep/n26/cmd/complete/redirect latencies
%   are UNCALIBRATED [A] abstractions -- sweep them; do NOT present as standardized.
%   T304/Qout/T310/accessSINR should be passed in from the frozen cfg by the driver.
%
%   HO = inter_rat_ho_procedure(t, servSINR, lteSINR, tTrigger)          % A1 defaults
%   HO = inter_rat_ho_procedure(t, servSINR, lteSINR, tTrigger, params)
% ------------------------------------------------------------------------
[P,tags] = default_params();
if nargin >= 5 && ~isempty(params)
    f = fieldnames(params); for i=1:numel(f), P.(f{i}) = params.(f{i}); end
end
t = t(:); servSINR = servSINR(:); lteSINR = lteSINR(:);
mode = upper(P.architectureMode);

HO = struct('outcome','NOTRIG','architectureMode',mode,'sequenceContinuity',false, ...
    't_report',NaN,'t_decision',NaN,'t_prep',NaN,'t_cmd',NaN,'t_access',NaN,'t_complete',NaN, ...
    'dec_s',NaN,'prep_s',NaN,'cmd_s',NaN,'access_s',NaN,'complete_s',NaN, ...
    'interruption_s',NaN,'e2e_s',NaN,'admitted',NaN, ...
    't_servLost',NaN,'t_hof',NaN,'eventSequence','','params',P,'tags',{tags});
if ~isfinite(tTrigger), return; end

t_report   = tTrigger;
t_decision = t_report + P.T_decision_s;

% RLF before execution: serving NR below Qout sustained for T310 in [report, cmd]
% (computed after t_cmd is known, below).

switch mode
    case {'A1','B1'}
        n26 = strcmp(mode,'B1') * P.T_n26_s;            % AMF-MME context transfer (B1 only)
        if P.prepPrepared
            % P-CHO: target prepared ahead of the measured report -> prep latency
            % (and N26) overlap the good-link period; execution needs only decision+cmd.
            t_prep = t_report;                          % preparation already complete
            admitted = P.admittedAhead;                 % admission decided at the ahead-of-time check
            t_cmd = t_decision + P.T_cmd_s;
        else
            t_prep = t_decision + P.T_prep_s + n26;
            % target admission: LTE target viable during preparation?
            admitted = true;
            if P.admissionEnabled
                via = sustained_above(t, lteSINR, P.admitSINR_dB, P.admitDwell_s, t_decision, t_prep);
                admitted = isfinite(via);
            end
            t_cmd = t_prep + P.T_cmd_s;                 % UE leaves NR; T304 starts
        end
        tw1   = min(t(end), t_cmd + P.T304_s);
        servLost = sustained_below(t, servSINR, P.Qout_dB, P.T310_s, t_report, min(t(end),t_cmd));
        [t_access,t_complete] = access_complete(t, lteSINR, t_cmd, tw1, P.accessSINR_dB, P.T_rach_s, P.T_complete_s, 0);
        if isfinite(servLost) && servLost <= t_cmd
            outcome='RLF'; t_access=NaN; t_complete=NaN;
        elseif ~admitted
            outcome='PREP_REJECT'; t_cmd=NaN; t_access=NaN; t_complete=NaN;
        elseif isfinite(t_access)
            outcome='SUCCESS';
        else
            % HOF vs RLF by EVENT PRECEDENCE (not a silent instantaneous relabel): if the
            % serving link sustained below Qout for T310 within [report, window-end] at or
            % before the HOF instant, the RADIO LINK failed first -> RLF; otherwise the
            % handover failed with the serving link still alive -> HOF. Both times recorded.
            t_hofDecl = tw1; HO.t_hof = t_hofDecl; t_complete=NaN;
            servLostFull = sustained_below(t, servSINR, P.Qout_dB, P.T310_s, t_report, tw1);
            HO.t_servLost = servLostFull;
            if isfinite(servLostFull) && servLostFull <= t_hofDecl
                outcome='RLF'; HO.eventSequence=sprintf('serving-RLF@%.2fs before HOF@%.2fs', servLostFull, t_hofDecl);
            else
                outcome='HOF'; HO.eventSequence=sprintf('HOF@%.2fs (serving alive)', t_hofDecl);
            end
        end
        HO.sequenceContinuity = strcmp(mode,'A1');       % lossless capable only within 5GC
        HO.admitted = admitted;
        HO.t_prep = t_prep;

    case 'B2'   % no N26 -> redirection (no target preparation)
        t_prep = NaN;                                    % no preparation stage
        t_cmd  = t_decision + P.T_cmd_s;                 % RRCRelease w/ redirect
        tw1    = min(t(end), t_cmd + P.T304_s + P.T_redirect_s);  % connectionless re-access window
        servLost = sustained_below(t, servSINR, P.Qout_dB, P.T310_s, t_report, min(t(end),t_cmd));
        % redirection adds a connectionless re-access gap (T_redirect) to the interruption
        [t_access,t_complete] = access_complete(t, lteSINR, t_cmd, tw1, P.accessSINR_dB, P.T_rach_s, P.T_complete_s, P.T_redirect_s);
        if isfinite(servLost) && servLost <= t_cmd
            outcome='RLF'; t_access=NaN; t_complete=NaN;
        elseif isfinite(t_access)
            outcome='REDIRECT';                          % scored separately from HO
        else
            t_hofDecl = tw1; HO.t_hof = t_hofDecl; t_complete=NaN;
            servLostFull = sustained_below(t, servSINR, P.Qout_dB, P.T310_s, t_report, tw1);
            HO.t_servLost = servLostFull;
            if isfinite(servLostFull) && servLostFull <= t_hofDecl
                outcome='RLF'; HO.eventSequence=sprintf('serving-RLF@%.2fs before HOF@%.2fs', servLostFull, t_hofDecl);
            else
                outcome='HOF'; HO.eventSequence=sprintf('HOF@%.2fs (serving alive)', t_hofDecl);
            end
        end
        HO.sequenceContinuity = false; HO.admitted = NaN; HO.t_prep = NaN;

    otherwise
        error('inter_rat_ho_procedure:mode','unknown architectureMode %s', mode);
end

HO.outcome=outcome; HO.t_report=t_report; HO.t_decision=t_decision;
HO.t_cmd=t_cmd; HO.t_access=t_access; HO.t_complete=t_complete;
HO.dec_s      = t_decision - t_report;
HO.prep_s     = HO.t_prep  - t_decision;
HO.cmd_s      = t_cmd      - HO.t_prep;
if isnan(HO.cmd_s), HO.cmd_s = t_cmd - t_decision; end   % B2 has no prep stage
HO.access_s   = t_access   - t_cmd;
HO.complete_s = t_complete - t_access;
HO.interruption_s = t_complete - t_cmd;      % radio interruption (SUCCESS/REDIRECT)
HO.e2e_s      = t_complete - t_report;
end

% ===== helpers ===========================================================
function [P,tags] = default_params()
P = struct(); tags = struct();
P.architectureMode = 'A1';  tags.architectureMode = '[C] controlled factor {A1,B1,B2}';
P.T_decision_s = 0.020;     tags.T_decision_s = '[A] uncalibrated';
P.T_prep_s     = 0.050;     tags.T_prep_s     = '[A] uncalibrated (target admission + inter-node prep)';
P.T_n26_s      = 0.030;     tags.T_n26_s      = '[A] uncalibrated (B1 AMF-MME N26 context transfer)';
P.T_cmd_s      = 0.010;     tags.T_cmd_s      = '[A] uncalibrated';
P.T_rach_s     = 0.015;     tags.T_rach_s     = '[A] uncalibrated (LTE RACH/access execution, grid-independent)';
P.T304_s       = 0.200;     tags.T304_s       = '[S/C] pass from cfg.mobility (execution guard)';
P.T_complete_s = 0.020;     tags.T_complete_s = '[A] uncalibrated';
P.T_redirect_s = 0.100;     tags.T_redirect_s = '[A] uncalibrated (B2 connectionless re-access)';
P.accessSINR_dB= 0.0;       tags.accessSINR_dB= '[C] pass from cfg (RACH/access viability)';
P.accessDwell_s= 0.040;     tags.accessDwell_s= '[A] 1 sample at 40 ms grid';
P.admitSINR_dB = -3.0;      tags.admitSINR_dB = '[C] target admission viability threshold';
P.admitDwell_s = 0.040;     tags.admitDwell_s = '[A] 1 sample at 40 ms grid';
P.admissionEnabled = false; tags.admissionEnabled = '[C] default off = undefended baseline';
P.prepPrepared = false;     tags.prepPrepared = '[C] P-CHO: target prepared ahead; prep latency overlapped';
P.admittedAhead = true;     tags.admittedAhead = '[C] P-CHO: admission result from the ahead-of-time check';
P.Qout_dB      = -8.0;      tags.Qout_dB      = '[S] pass from cfg (RLM out-of-sync)';
P.T310_s       = 1.0;       tags.T310_s       = '[S] pass from cfg (RLF timer)';
end

function tt = sustained_above(t, x, thr, dwell, t0, t1)
tt = Inf; dt = median(diff(t)); need = max(1,round(dwell/dt)); run = 0;
for n = 1:numel(t)
    if t(n) < t0, continue; end
    if t(n) > t1, break; end
    if x(n) >= thr, run = run + 1; else, run = 0; end
    if run >= need, tt = t(n); return; end
end
end

function tt = sustained_below(t, x, thr, dwell, t0, t1)
tt = Inf; dt = median(diff(t)); need = max(1,round(dwell/dt)); run = 0;
for n = 1:numel(t)
    if t(n) < t0, continue; end
    if t(n) > t1, break; end
    if x(n) < thr, run = run + 1; else, run = 0; end
    if run >= need, tt = t(n); return; end
end
end

function [t_access, t_complete] = access_complete(t, lteSINR, t_cmd, tw1, accessSINR, T_rach, T_complete, extraGap)
% LTE target access, DECOUPLED from the 40 ms measurement grid: the grid only
% tests target viability (LTE SINR > accessSINR); the access itself takes a fixed
% RACH latency T_rach (+ extraGap for redirection). If viable at command time the
% UE accesses immediately (no spurious grid wait); otherwise it waits for the first
% viable sample within [t_cmd, tw1]. Returns NaN,NaN on no viable sample (-> HOF).
t_access = NaN; t_complete = NaN;
idx_cmd = find(t >= t_cmd, 1, 'first');
idx_end = find(t <= tw1,  1, 'last');
if isempty(idx_cmd) || isempty(idx_end) || idx_end < idx_cmd, return; end
win = idx_cmd:idx_end;
viable = win(lteSINR(win) > accessSINR);
if isempty(viable), return; end                 % target never viable in window -> HOF
if viable(1) == idx_cmd, wait = 0; else, wait = t(viable(1)) - t_cmd; end
t_access   = t_cmd + wait + T_rach + extraGap;  % grid-independent access latency
t_complete = t_access + T_complete;
end
