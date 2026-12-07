function HO = brahc_controller_v2(t, servSINR, tgtSINR, tMeasB2, P, B)
% BRAHC_CONTROLLER_V2  RA-BRAHC: Risk-Aware, RSRP-triggered, jamming-aware,
% multi-target inter-RAT handover control (change C12++).
% ------------------------------------------------------------------------
% Closes the suppression blind spot of v1. Three Rel-19-compliant additions:
%   1. RSRP-TRIGGERED B2 (tMeasB2 computed on RSRP, which the jammer cannot bury --
%      RSRP is signal-only, attack-invariant). The attacker can no longer SILENTLY
%      DENY the handover by burying the neighbour's SINR/RSRQ: B2 still fires.
%   2. TARGET-JAMMING DETECTION: a candidate whose RSRP would trigger B2 but whose
%      SINR is collapsed is JAMMED (not genuinely weak). Such a target is skipped.
%   3. MULTI-TARGET SELECTION: among LTE candidates, commit to the earliest
%      SUSTAINED-VIABLE one (switch away from a jammed primary). If none is viable
%      and the serving link turns critical, make an informed EMERGENCY attempt on the
%      best candidate rather than silently stranding (RLF).
% Serving-side extended confirmation (v1) is retained to reject transient NR drops.
%
% tgtSINR : [N x nTargets] SINR of each candidate LTE target (column 1 = primary).
% tMeasB2 : RSRP-triggered B2 time (s) -- attack-invariant, so finite even under
%           suppression. HO.brahcAction in {ADMIT, SWITCH_TARGET, EMERGENCY,
%           REJECT_TRANSIENT, HELD, NOTRIG}; HO.target = chosen target index.
% ------------------------------------------------------------------------
if nargin<6||isempty(B), B=default_b(); else, B=fill_b(B); end
t=t(:); servSINR=servSINR(:); dt=median(diff(t)); nT=size(tgtSINR,2);
HO=inter_rat_ho_procedure(t,servSINR,tgtSINR(:,1),Inf,P); HO.brahcAction='NOTRIG'; HO.target=0;
HO.ctrlVersion='v2.4-heldfix';      % HELD outputs NO_HO; RLF scored consistently (sustained Qout/T310)
if ~isfinite(tMeasB2), return; end

% 1. serving-side confirmation (reject transient NR drops)
tConf=tMeasB2+B.confirmExtra_s; iw=(t>tMeasB2)&(t<=tConf);
if nnz(iw)>0 && mean(servSINR(iw)>B.servLowThresh_dB+B.confirmMargin_dB)>B.rejectFrac
    HO.brahcAction='REJECT_TRANSIENT'; HO.outcome='NO_HO'; return;
end

% 2+3. jamming-aware multi-target selection from tConf
need=max(1,round(B.targetViableDwell_s/dt));
i0=find(t>=tConf,1,'first'); if isempty(i0), i0=numel(t); end
iEnd=find(t<=tConf+B.holdTimeout_s,1,'last'); if isempty(iEnd), iEnd=numel(t); end
bestT=0; bestTime=Inf;
for g=1:nT
    tv=first_viable(tgtSINR(:,g),B.targetViableSINR_dB,need,i0,iEnd,t);
    if tv<bestTime, bestTime=tv; bestT=g; end       % earliest-viable candidate (skips jammed)
end
tCrit=first_below(servSINR,B.servingCritical_dB,i0,iEnd,t);   % serving-link turns critical
% EMERGENCY only to a VIABLE target, prepared early. If NO target is viable (all jammed),
% emergency-handing-over to a jammed target would STRAND the UE -- it leaves a still-alive NR
% for a doomed access and RLFs immediately, strictly WORSE than holding (exp53 found this
% harms: 88% vs 65% reactive). So when no viable target exists, fall through to HELD on NR.
if isfinite(tCrit) && isfinite(bestTime) && tCrit<bestTime
    HO=inter_rat_ho_procedure(t,servSINR,tgtSINR(:,bestT),tCrit,P);   % emergency-prepare the VIABLE target early
    HO.brahcAction='EMERGENCY'; HO.target=bestT;
    HO=donoharm(HO,servSINR,tCrit,P.Qout_dB,t); return;              % hold if it would fail while NR alive
end
if bestT==0 || ~isfinite(bestTime)
    % no viable target -> HOLD on NR. Output NO_HO; whether this becomes RLF is decided by the
    % SCORER using the consistent sustained-Qout/T310 criterion -- NOT a single momentary dip
    % (the earlier any(serv<Qout) over-declared RLF and made RA-BRAHC look worse than reactive).
    HO.outcome='NO_HO'; HO.brahcAction='HELD'; HO.target=0; return;
end
HO=inter_rat_ho_procedure(t,servSINR,tgtSINR(:,bestT),bestTime,P);
if bestT>1, HO.brahcAction='SWITCH_TARGET'; else, HO.brahcAction='ADMIT'; end
HO.target=bestT;
HO=donoharm(HO,servSINR,bestTime,P.Qout_dB,t);   % hold if committing would fail while NR alive
end

% DO-NO-HARM guard: RA-BRAHC's RSRP trigger fires despite SINR suppression and its viability
% check can pass on a BRIEFLY-viable jammed target, committing the UE (via ADMIT or EMERGENCY)
% to a handover that then FAILS access -> stranding, worse than reactive's passive hold. If the
% committed HO would fail (HOF/RLF) while the serving link is still ALIVE at the trigger, HOLD
% on NR instead; the UE then RLFs only if NR genuinely dies afterwards. A defence must never be
% worse than doing nothing. (exp53: without this, single jammed target gave 88% vs 65% reactive.)
function HO=donoharm(HO,serv,tTrig,Qout,t)
if ismember(HO.outcome,{'HOF','RLF'})
    ix=find(t>=tTrig,1,'first');
    if ~isempty(ix) && serv(ix)>Qout
        HO.outcome='NO_HO';   % held on NR; RLF decided consistently by the scorer (sustained Qout/T310)
        HO.brahcAction='HELD'; HO.target=0;
    end
end
end

% ===== helpers ===========================================================
function B=default_b()
B=struct('servLowThresh_dB',10,'confirmExtra_s',0.320,'confirmMargin_dB',1.0,'rejectFrac',0.30, ...
         'targetViableSINR_dB',3.0,'targetViableDwell_s',0.160,'servingCritical_dB',-6.0,'holdTimeout_s',2.0);
end
function B=fill_b(B), d=default_b(); f=fieldnames(d); for i=1:numel(f), if ~isfield(B,f{i})||isempty(B.(f{i})), B.(f{i})=d.(f{i}); end, end, end
function tv=first_viable(x,thr,need,i0,iEnd,t)
tv=Inf; run=0; for n=i0:iEnd, if x(n)>=thr, run=run+1; else, run=0; end, if run>=need, tv=t(n); return; end, end
end
function tb=first_below(x,thr,i0,iEnd,t)
tb=Inf; for n=i0:iEnd, if x(n)<thr, tb=t(n); return; end, end
end
function s=tern(c,a,b), if c, s=a; else, s=b; end, end
