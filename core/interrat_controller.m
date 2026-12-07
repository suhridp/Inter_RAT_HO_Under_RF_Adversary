function HO = interrat_controller(ctrl, t, servSINR, lteSINR, tMeasB2, tPredB2, P)
% INTERRAT_CONTROLLER  The three inter-RAT mobility controller arms (change C6,
% spec section 5.3). Wraps inter_rat_ho_procedure with the arm's commit policy.
% ------------------------------------------------------------------------
%   'reactive' : execute the HO on the MEASURED B2 (baseline).
%   'forecast' : execute on the PREDICTED B2 -- commit early on the forecast
%                (vulnerable predictive baseline: early commitment + false-B2 risk).
%   'pcho'     : P-CHO-inspired -- PREPARE the target (and decide admission) on the
%                PREDICTED B2, but EXECUTE on the MEASURED B2. The preparation
%                latency overlaps the still-good serving link, so e2e drops WITHOUT
%                committing early to a possibly-compromised target. A research-defined
%                conditional-preparation strategy, NOT a standardized inter-RAT CHO.
%
% tMeasB2 : measured Event-B2 trigger time (s), from the C1-C4 chain.
% tPredB2 : predicted Event-B2 time (s). For now a lead-time proxy (tMeas - lead);
%           the retrained event predictor (C9) supplies real times + false alarms.
% P       : procedure params (from interrat_architecture_config).
% HO      : inter_rat_ho_procedure output, with HO.controller set.
%
% Note: for architecture B2 (redirection) there is no target preparation, so 'pcho'
% reduces to reactive redirection (prepPrepared is ignored by the B2 branch).
% ------------------------------------------------------------------------
if nargin < 7 || isempty(P), P = struct(); end
switch lower(ctrl)
    case 'reactive'
        P.prepPrepared = false;
        HO = inter_rat_ho_procedure(t, servSINR, lteSINR, tMeasB2, P);
    case 'forecast'
        P.prepPrepared = false;
        HO = inter_rat_ho_procedure(t, servSINR, lteSINR, tPredB2, P);   % early commit
    case 'pcho'
        % admission decided AHEAD, at the predicted B2 (target must be admittable then)
        admitAhead = true;
        if getf(P,'admissionEnabled',false) && isfinite(tPredB2)
            aS = getf(P,'admitSINR_dB',-3.0); aD = getf(P,'admitDwell_s',0.040);
            Tp = getf(P,'T_prep_s',0.050);
            admitAhead = isfinite(first_above(t, lteSINR, aS, aD, tPredB2, tPredB2+Tp));
        end
        P.prepPrepared = true; P.admittedAhead = admitAhead;
        HO = inter_rat_ho_procedure(t, servSINR, lteSINR, tMeasB2, P);    % execute on measured B2
    otherwise
        error('interrat_controller:ctrl','unknown controller %s', ctrl);
end
HO.controller = lower(ctrl);
end

% ===== helpers ===========================================================
function v = getf(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function tt = first_above(t, x, thr, dwell, t0, t1)
tt = Inf; dt = median(diff(t)); need = max(1,round(dwell/dt)); run = 0;
for n = 1:numel(t)
    if t(n) < t0, continue; end
    if t(n) > t1, break; end
    if x(n) >= thr, run = run + 1; else, run = 0; end
    if run >= need, tt = t(n); return; end
end
end
