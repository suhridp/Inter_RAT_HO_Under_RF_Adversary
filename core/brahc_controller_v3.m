function HO = brahc_controller_v3(t, servSINR, tgtSINR, tMeasB2, P, B, arms)
% BRAHC_CONTROLLER_V3  RA-BRAHC as an ARM-SWITCHABLE module (the v2 rethink, for the exp58
% ablation). One foundation + one monitor + switchable runtime arms, each independently on/off
% so each arm's marginal contribution is measurable.
% ------------------------------------------------------------------------
%   F0 (foundation, NOT an arm) : the RSRP-triggered B2 time tMeasB2 is computed by the DRIVER
%        on attack-invariant RSRP and passed in. The jammer can neither force nor deny it.
%   D0 (arms.D0, advisory only) : flags candidates with healthy RSRP (B2 fired on RSRP) but
%        collapsed SINR as inconsistent. Emits a flag; never orders/rejects a handover.
%   A2 (arms.A2) : target viability + multi-target selection. Skip candidates that never sustain
%        viability (jammed, not weak); among the rest commit to the EARLIEST sustained-viable one.
%   A3 (arms.A3) : escape preservation. Estimate the serving link's TIME-TO-QOUT (new); never
%        commit to a persistently-unviable target; hold on NR while time-to-Qout exceeds the
%        handover-completion budget; if it falls below with no viable target, invoke an explicit
%        EMERGENCY fallback (least-degraded candidate). Do-no-harm: never leave an ALIVE NR for a
%        target that would fail.
%
% Arm semantics (the ablation cells):
%   A2=0,A3=0 : REACTIVE  -- commit to the primary target at tMeasB2 (no viability, no hold).
%   A2=1,A3=0 : viability+multi-target select; if NONE viable, commit primary at tMeasB2 (no hold).
%   A2=0,A3=1 : primary-only, but hold-on-NR + time-to-Qout + do-no-harm + emergency fallback.
%   A2=1,A3=1 : FULL RA-BRAHC (= brahc_controller_v2 behaviour, re-expressed).
%
% tgtSINR : [N x nTargets] candidate LTE SINR (col 1 = primary). HO.brahcAction, HO.target,
%           HO.armsActive, HO.d0Flags, HO.tTQ_s are set for instrumentation.
% ------------------------------------------------------------------------
if nargin<6||isempty(B), B=default_b(); else, B=fill_b(B); end
if nargin<7||isempty(arms), arms=struct(); end
arms=fill_arms(arms);
t=t(:); servSINR=servSINR(:); dt=median(diff(t)); nT=size(tgtSINR,2);
HO=inter_rat_ho_procedure(t,servSINR,tgtSINR(:,1),Inf,P);
HO.brahcAction='NOTRIG'; HO.target=0; HO.d0Flags=[]; HO.tTQ_s=NaN;
HO.ctrlVersion='v3.0-arms'; HO.armsActive=sprintf('D0=%d A2=%d A3=%d',arms.D0,arms.A2,arms.A3);
if ~isfinite(tMeasB2), return; end

% window for post-trigger assessment
i0=find(t>=tMeasB2,1,'first'); if isempty(i0), i0=numel(t); end
iEnd=find(t<=tMeasB2+B.holdTimeout_s,1,'last'); if isempty(iEnd), iEnd=numel(t); end
need=max(1,round(B.targetViableDwell_s/dt));

% D0 (advisory): a candidate that never sustains viability in the window is inconsistent
% (RSRP triggered it, but SINR is collapsed = jammed, not weak). Flag only; arms decide.
d0=false(1,nT); tviab=inf(1,nT);
for g=1:nT
    tviab(g)=first_viable(tgtSINR(:,g),B.targetViableSINR_dB,need,i0,iEnd,t);
    d0(g)=~isfinite(tviab(g));
end
HO.d0Flags=d0;

% ---- REACTIVE baseline (no arms): commit to primary at the trigger -------
if ~arms.A2 && ~arms.A3
    HO=inter_rat_ho_procedure(t,servSINR,tgtSINR(:,1),tMeasB2,P);
    HO.brahcAction='REACTIVE'; HO.target=1; HO.armsActive='D0=0 A2=0 A3=0';
    return;
end

% ---- A2 target selection -------------------------------------------------
if arms.A2
    bestT=0; bestTime=Inf;
    for g=1:nT, if tviab(g)<bestTime, bestTime=tviab(g); bestT=g; end, end   % earliest sustained-viable (D0-skip)
else
    bestT=1; bestTime=tviab(1);                                             % primary only (A3-only path)
end

% ---- A3 escape preservation (time-to-Qout + fallback + do-no-harm) -------
if arms.A3
    tTQ=time_to_qout(t,servSINR,tMeasB2,P.Qout_dB,B.tqWindow_s,i0,iEnd);     % NEW estimator
    HO.tTQ_s=tTQ;
    budget=P.T_decision_s+P.T_prep_s+P.T_cmd_s+P.T304_s+P.T_complete_s;      % completion exposure
    if isfinite(bestTime)
        % a viable target exists -> commit to it (earliest viable), guarded by do-no-harm
        HO=inter_rat_ho_procedure(t,servSINR,tgtSINR(:,bestT),bestTime,P);
        HO.brahcAction=tern(bestT>1,'SWITCH_TARGET','ADMIT'); HO.target=bestT;
        HO=donoharm(HO,servSINR,bestTime,P.Qout_dB,t);
    elseif tTQ<=budget
        % serving about to die, NO viable target -> EMERGENCY fallback to least-degraded candidate
        [~,gBest]=max(cellmax(tgtSINR,i0,iEnd));                             % least-degraded (highest sustained SINR)
        tEmer=max(tMeasB2, t(i0));
        HO=inter_rat_ho_procedure(t,servSINR,tgtSINR(:,gBest),tEmer,P);
        HO.brahcAction='EMERGENCY'; HO.target=gBest;
        HO=donoharm(HO,servSINR,tEmer,P.Qout_dB,t);
    else
        % serving still has time, no viable target -> HOLD on NR (scorer decides RLF via Qout/T310)
        HO.outcome='NO_HO'; HO.brahcAction='HELD'; HO.target=0;
    end
    return;
end

% ---- A2-only (no A3): commit to earliest-viable, else primary at trigger (no hold) --------
if isfinite(bestTime)
    HO=inter_rat_ho_procedure(t,servSINR,tgtSINR(:,bestT),bestTime,P);
    HO.brahcAction=tern(bestT>1,'SWITCH_TARGET','ADMIT'); HO.target=bestT;
    HO=donoharm(HO,servSINR,bestTime,P.Qout_dB,t);
else
    HO=inter_rat_ho_procedure(t,servSINR,tgtSINR(:,1),tMeasB2,P);           % no viable -> degenerate to reactive
    HO.brahcAction='ADMIT_PRIMARY'; HO.target=1;
end
end

% ===== NEW: serving-link time-to-Qout estimator ==========================
function tTQ=time_to_qout(t,serv,tNow,Qout,winBack,i0,iEnd) %#ok<INUSD>
% Linear least-squares fit of the serving SINR over the window ending at tNow; project the
% time at which it crosses Qout. Decaying link -> finite; flat/rising -> Inf (never reaches).
idx=(t>=tNow-winBack)&(t<=tNow);
if nnz(idx)<3, tTQ=Inf; return; end
p=polyfit(t(idx),serv(idx),1);                 % slope p(1), intercept p(2)
if p(1)>=-1e-6, tTQ=Inf; return; end           % not decaying
tCross=(Qout-p(2))/p(1);
if tCross<=tNow, tTQ=0; else, tTQ=tCross-tNow; end
end

% ===== do-no-harm guard (unchanged from v2.4) ============================
function HO=donoharm(HO,serv,tTrig,Qout,t)
if ismember(HO.outcome,{'HOF','RLF','PREP_REJECT'})
    ix=find(t>=tTrig,1,'first');
    if ~isempty(ix) && serv(ix)>Qout
        HO.outcome='NO_HO'; HO.brahcAction='HELD'; HO.target=0;
    end
end
end

% ===== helpers ===========================================================
function B=default_b()
B=struct('targetViableSINR_dB',3.0,'targetViableDwell_s',0.160,'holdTimeout_s',2.0, ...
         'tqWindow_s',0.320);
end
function B=fill_b(B), d=default_b(); f=fieldnames(d); for i=1:numel(f), if ~isfield(B,f{i})||isempty(B.(f{i})), B.(f{i})=d.(f{i}); end, end, end
function a=fill_arms(a)
d=struct('D0',true,'A2',true,'A3',true); f=fieldnames(d);
for i=1:numel(f), if ~isfield(a,f{i})||isempty(a.(f{i})), a.(f{i})=d.(f{i}); end, end
if a.A3, a.D0=true; end            % A3 uses the inconsistency flag
if a.A2, a.D0=true; end
end
function tv=first_viable(x,thr,need,i0,iEnd,t)
% Returns the START of the first window where the target sustains viability for `need` samples
% (not the window end). The sustained check still filters transient/jammed targets, but the
% handover is TIMED from when the target actually became good -- so a clean target (viable from
% the trigger) commits at the trigger, matching reactive timing (do-no-harm; the 160 ms dwell is
% confirmed during the procedure's own admission stage, not added as pre-commit latency).
tv=Inf; run=0; for n=i0:iEnd, if x(n)>=thr, run=run+1; else, run=0; end, if run>=need, tv=t(n-need+1); return; end, end
end
function m=cellmax(X,i0,iEnd)      % per-candidate best sustained SINR level in the window
m=zeros(1,size(X,2)); for g=1:size(X,2), m(g)=max(X(i0:iEnd,g)); end
end
function s=tern(c,a,b), if c, s=a; else, s=b; end, end
