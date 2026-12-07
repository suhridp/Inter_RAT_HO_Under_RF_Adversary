function res = mobility_cycle_count_v3(nrSINR, lteSINR, p)
% MOBILITY_CYCLE_COUNT_V3  Bidirectional NR<->LTE mobility with a SYMMETRIC Event-B2
% return (the correction the 19 Nov ping-pong review required), counting COMPLETED
% handovers in both directions.
% ------------------------------------------------------------------------
% Why v3 (vs v2): v2 used an ABSOLUTE B1 return (NR neighbour recovers above a threshold),
% which does NOT respond to LTE-band jamming -- so it could never show an alternating-band
% (two-band) pump. v3 uses the STANDARDS-SYMMETRIC trigger in BOTH directions:
%   NR -> LTE : Event B2  (NR serving + Hys < Th1) AND (LTE neighbour - Hys > Th2)
%   LTE -> NR : Event B2  (LTE serving + Hys < Th1) AND (NR neighbour - Hys > Th2)
% so jamming the LTE band (LTE serving worse) DRIVES the return, exactly as an
% alternating-band attacker intends. Both directions are COMPLETED-HO gated (the target
% must be accessible within a T304 window) -- not a currentRAT flip.
%
% Serving measurements are continuous (L3 only); the inter-RAT NEIGHBOUR measurement is
% gapped (inter_rat_meas_gap) in both directions. STRICT ping-pong = a completed
% NR->LTE->NR return to the same NR cell within T_PP; otherwise a RAT round-trip.
%
% The attacker lives in the DRIVER: it supplies nrSINR / lteSINR already carrying whatever
% band is jammed when (blind, absolute-time). v3 is attacker-agnostic and reads no state.
%
% nrSINR, lteSINR : [N x 1] per-RAT SINR traces (dB), already carrying the attack.
% p : struct (t, aL3, gapP, gapDly, Th1, Th2, Hys, ttt, MTS, accessSINR, accessDwell,
%     cmdLead, T304, T_PP, nrCellId).
% res : struct (nStrictPP, nRoundTrip, nFwdHO, nRetHO, nFwdEvents, nRetEvents, hoTimes).
% ------------------------------------------------------------------------
t=p.t(:); N=numel(t); dt=median(diff(t)); need=max(1,round(p.ttt/dt)); cell0=getdeff(p,'nrCellId',1);
% L3 coefficients: SERVING measurements are continuous (40 ms) -> aL3; the inter-RAT
% NEIGHBOUR is only refreshed at the gap cadence (~80 ms) -> aNbr (fc=4 @ 80 ms = 0.242,
% l3_alpha_rel19(4,0.080,0.200)). The neighbour is GAP-THEN-FILTERED (filter only at fresh
% gap samples, hold between) -- NOT filtered at 40 ms as if continuously measured (review fix).
aNbr=getdeff(p,'aL3gap',0.242);
fServNR =l3_filter(nrSINR(:),p.aL3);                 % NR serving (continuous, 40 ms)
fServLTE=l3_filter(lteSINR(:),p.aL3);                % LTE serving (continuous, 40 ms)
[MgL,avL,~,smL]=inter_rat_meas_gap(lteSINR(:),t,p.gapP,0,p.gapDly);   % gap RAW LTE neighbour
gNbrLTE=l3_gapfilt(MgL,smL,aNbr);                    % then filter at gap cadence
[MgN,avN,~,smN]=inter_rat_meas_gap(nrSINR(:),t,p.gapP,0,p.gapDly);    % gap RAW NR neighbour
gNbrNR =l3_gapfilt(MgN,smN,aNbr);
fServNR=fServNR(:); fServLTE=fServLTE(:); gNbrLTE=gNbrLTE(:); gNbrNR=gNbrNR(:);
avL=logical(avL(:)); avN=logical(avN(:)); nrSINR=nrSINR(:); lteSINR=lteSINR(:);

state=1; lastSwitch=t(1)-p.MTS; run=0; departT=NaN;
nStrict=0; nRound=0; nFwd=0; nRet=0; nFe=0; nRe=0; hoTimes=[];
for i=1:N
    if t(i)-lastSwitch < p.MTS, run=0; continue; end
    if state==1                                      % on NR: forward B2 -> LTE
        c=(fServNR(i)+p.Hys<p.Th1) & (gNbrLTE(i)-p.Hys>p.Th2) & avL(i);
        if c, run=run+1; else, run=0; end
        if run>=need
            nFe=nFe+1; tb=t(i);
            tc=access_ok(lteSINR, p.accessSINR, p.accessDwell, t, tb+p.cmdLead, tb+p.cmdLead+p.T304);
            if isfinite(tc), state=2; nFwd=nFwd+1; lastSwitch=tc; departT=tc; hoTimes(end+1)=tc; end %#ok<AGROW>
            run=0;
        end
    else                                             % on LTE: return B2 -> NR (LTE serving bad + NR nbr good)
        c=(fServLTE(i)+p.Hys<p.Th1) & (gNbrNR(i)-p.Hys>p.Th2) & avN(i);
        if c, run=run+1; else, run=0; end
        if run>=need
            nRe=nRe+1; tr=t(i);
            tc=access_ok(nrSINR, p.accessSINR, p.accessDwell, t, tr+p.cmdLead, tr+p.cmdLead+p.T304);
            if isfinite(tc)
                state=1; nRet=nRet+1; lastSwitch=tc; hoTimes(end+1)=tc; %#ok<AGROW>
                if isfinite(departT) && (tc-departT)<=p.T_PP, nStrict=nStrict+1; else, nRound=nRound+1; end
            end
            run=0;
        end
    end
end
res=struct('nStrictPP',nStrict,'nRoundTrip',nRound,'nFwdHO',nFwd,'nRetHO',nRet, ...
    'nFwdEvents',nFe,'nRetEvents',nRe,'hoTimes',hoTimes);
end

% ===== helpers ===========================================================
function tc=access_ok(x, thr, dwell, t, t0, t1)
x=x(:); tc=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t)
    if t(n)<t0, continue; end
    if t(n)>t1, break; end
    if x(n)>=thr, run=run+1; else, run=0; end
    if run>=need, tc=t(n); return; end
end
end
function F=l3_gapfilt(Mg,sm,a)
% L3-filter a gapped-and-held trace ONLY at fresh gap-sample instants (gap cadence), holding
% the filtered value between samples. This is the correct order for an inter-RAT neighbour
% that is refreshed once per gap period, not every 40 ms.
Mg=Mg(:); sm=logical(sm(:)); N=numel(Mg); F=nan(N,1); st=NaN;
for n=1:N
    if sm(n) && isfinite(Mg(n))
        if isnan(st), st=Mg(n); else, st=(1-a)*st + a*Mg(n); end
    end
    F(n)=st;
end
end
function v=getdeff(s,f,d), if isstruct(s)&&isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
