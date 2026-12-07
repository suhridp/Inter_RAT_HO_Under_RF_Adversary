function res = mobility_cycle_count_v2(nrServ, nrNbrFromLTE, lteSINR, p)
% MOBILITY_CYCLE_COUNT_V2  Bidirectional NR<->LTE mobility that counts COMPLETED inter-RAT
% handovers (procedure-gated), distinguishes STRICT ping-pong from a RAT round-trip, and
% reports event-level crossings separately. Rebuilt in response to the 19 Nov review.
% ------------------------------------------------------------------------
% What changed vs v1 (mobility_cycle_count):
%  * A direction switch is counted ONLY if the target is ACCESSIBLE (target SINR >=
%    accessSINR sustained for accessDwell) within a T304 access window after the event
%    trigger + command lead -- i.e. a COMPLETED handover, not just an event crossing.
%    v1 counted the event trigger itself; v2 keeps that count too (nB2events/nB1events)
%    so the event-vs-completed gap is visible.
%  * STRICT ping-pong = the UE returns to the SAME NR serving cell within T_PP of leaving
%    it; a return to a different NR cell, or after T_PP, is a RAT ROUND-TRIP (reported
%    separately). With a single fixed serving cell (servCellId scalar) strict reduces to
%    "completed return within T_PP"; the cell-id fields are exposed so a future multi-cell
%    target-selection model classifies correctly without changing this code.
%  * The caller supplies the traces, so the ORACLE vs BLIND attacker distinction lives in
%    the driver: oracle feeds a jammed on-NR trace + a released (clean) NR-from-LTE trace;
%    a blind periodic jammer feeds the SAME periodically-jammed trace to both. v2 itself is
%    attacker-agnostic.
%
% NOTE (still a simplification, stated honestly): the access gate is a system-level RACH
% viability test, not a full architecture-specific reverse procedure (A1 / B1-N26 / no-N26
% differ -- see the validation plan). It does NOT yet model target selection among the 19
% NR cells. It does count only COMPLETED handovers and enforces T_PP + MTS.
%
% nrServ       : [N x 1] NR serving SINR experienced WHILE CAMPED ON NR (dB).
% nrNbrFromLTE : [N x 1] NR neighbour SINR measured WHILE ON LTE (dB).
% lteSINR      : [N x 1] LTE link SINR (dB).
% p : struct with fields t, aL3, gapP, gapDly, Th1, Th2, Hys, ttt, MTS, returnMargin,
%     accessSINR, accessDwell, cmdLead, T304, T_PP, servCellId.
% res : struct (nHO_completed, nStrictPP, nRoundTrip, nReturns_completed,
%     nB2events, nB1events, departCells, returnCells, hoTimes).
% ------------------------------------------------------------------------
t=p.t(:); N=numel(t); dt=median(diff(t)); need=max(1,round(p.ttt/dt));
returnThresh=p.Th1+p.returnMargin; cell0=getdeff(p,'servCellId',1);
% measurement chains (L3 + inter-RAT gap), same stages as the forward engine
fServ=l3_filter(nrServ(:),p.aL3);
[gLte,avL]=inter_rat_meas_gap(l3_filter(lteSINR(:),p.aL3),t,p.gapP,0,p.gapDly);
[gNr ,avN]=inter_rat_meas_gap(l3_filter(nrNbrFromLTE(:),p.aL3),t,p.gapP,0,p.gapDly);
fServ=fServ(:); gLte=gLte(:); gNr=gNr(:); avL=logical(avL(:)); avN=logical(avN(:));
lteSINR=lteSINR(:); nrNbrFromLTE=nrNbrFromLTE(:);

state=1; lastSwitch=t(1)-p.MTS; run=0;
nHO=0; nStrict=0; nRound=0; nRet=0; nB2=0; nB1=0;
departT=NaN; departCell=cell0; hoTimes=[]; departCells=[]; returnCells=[];
for i=1:N
    if t(i)-lastSwitch < p.MTS, run=0; continue; end     % minimum time of stay
    if state==1                                          % ----- on NR: B2 -> LTE
        c=(fServ(i)+p.Hys<p.Th1) & (gLte(i)-p.Hys>p.Th2) & avL(i);
        if c, run=run+1; else, run=0; end
        if run>=need
            nB2=nB2+1; tb=t(i);
            tc=access_ok(lteSINR, p.accessSINR, p.accessDwell, t, tb+p.cmdLead, tb+p.cmdLead+p.T304);
            if isfinite(tc)                              % LTE accessible -> HO completes
                state=2; nHO=nHO+1; lastSwitch=tc; departT=tc; departCell=cell0;
                hoTimes(end+1)=tc; departCells(end+1)=cell0; %#ok<AGROW>
            end
            run=0;
        end
    else                                                 % ----- on LTE: B1 return -> NR
        c=(gNr(i)-p.Hys>returnThresh) & avN(i);
        if c, run=run+1; else, run=0; end
        if run>=need
            nB1=nB1+1; tr=t(i);
            tc=access_ok(nrNbrFromLTE, p.accessSINR, p.accessDwell, t, tr+p.cmdLead, tr+p.cmdLead+p.T304);
            if isfinite(tc)                              % NR accessible -> return completes
                state=1; nHO=nHO+1; nRet=nRet+1; lastSwitch=tc;
                retCell=cell0;  hoTimes(end+1)=tc; returnCells(end+1)=retCell; %#ok<AGROW>
                isStrict = (retCell==departCell) && isfinite(departT) && (tc-departT)<=p.T_PP;
                if isStrict, nStrict=nStrict+1; else, nRound=nRound+1; end
            end
            run=0;
        end
    end
end
res=struct('nHO_completed',nHO,'nStrictPP',nStrict,'nRoundTrip',nRound, ...
    'nReturns_completed',nRet,'nB2events',nB2,'nB1events',nB1, ...
    'departCells',departCells,'returnCells',returnCells,'hoTimes',hoTimes);
end

% ===== helpers ===========================================================
function tc=access_ok(x, thr, dwell, t, t0, t1)
% first time the target SINR x has been >= thr continuously for `dwell` within [t0,t1];
% Inf if the target is never viable long enough in the window (-> HO does not complete).
x=x(:); tc=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t)
    if t(n)<t0, continue; end
    if t(n)>t1, break; end
    if x(n)>=thr, run=run+1; else, run=0; end
    if run>=need, tc=t(n); return; end
end
end
function v=getdeff(s,f,d), if isstruct(s)&&isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
