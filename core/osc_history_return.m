function res = osc_history_return(nrSINR, lteSINR, p)
% OSC_HISTORY_RETURN  Oscillation-history return gate (Defence Method 4).
% ------------------------------------------------------------------------
% Bidirectional NR<->LTE mobility with COMPLETED-handover gating (as in
% mobility_cycle_count_v3), plus an oscillation-history gate on the RETURN:
% the attack's NR-good phase is genuinely clean NR, so no instantaneous check
% separates it from real recovery -- but the REPEATED good/bad/good PATTERN is
% the tell. If >= oscK returns have completed within the trailing oscWin, the
% controller escalates the minimum-time-of-stay to MTSesc before permitting the
% next return; a single legitimate return (no recent oscillation) returns at the
% base MTS with no penalty. This suppresses attack-induced ping-pong while
% preserving legitimate-return latency.
%
% nrSINR,lteSINR : [N x 1] per-RAT SINR (dB), already carrying any attack.
% p : .t .aL3 .gapP .gapDly .Th1 .Th2 .Hys .ttt .MTS .MTSesc .oscK .oscWin
%     .accessSINR .accessDwell .cmdLead .T304 .T_PP .policy ('fixed'|'osc')
% res : .nStrictPP .nRetHO .retDelays (completed-return delays, s) .hoTimes
% ------------------------------------------------------------------------
t=p.t(:); N=numel(t); dt=median(diff(t)); need=max(1,round(p.ttt/dt));
aNbr=gd(p,'aNbrGap',0.242); policy=gd(p,'policy','osc');
MTS=p.MTS; MTSesc=gd(p,'MTSesc',max(3.0,2*MTS)); oscK=gd(p,'oscK',2); oscWin=gd(p,'oscWin',6.0);

fServNR =l3_filter(nrSINR(:),p.aL3); fServLTE=l3_filter(lteSINR(:),p.aL3);
[MgL,avL,~,smL]=inter_rat_meas_gap(lteSINR(:),t,p.gapP,0,p.gapDly); gNbrLTE=l3_gapfilt(MgL,smL,aNbr);
[MgN,avN,~,smN]=inter_rat_meas_gap(nrSINR(:),t,p.gapP,0,p.gapDly); gNbrNR =l3_gapfilt(MgN,smN,aNbr);
avL=logical(avL(:)); avN=logical(avN(:));

state=1; run=0; lastSwitch=-Inf; departT=NaN;
nStrict=0; nRet=0; hoTimes=[]; retTimes=[]; retDelays=[]; retCondStart=NaN;
for i=1:N
    % effective MTS: escalate if recent oscillation and policy=osc
    curMTS=MTS;
    if strcmp(policy,'osc')
        recent = sum(retTimes >= t(i)-oscWin);
        if recent>=oscK, curMTS=MTSesc; end
    end
    if t(i)-lastSwitch < curMTS, run=0; continue; end
    if state==1                                        % on NR: forward B2 -> LTE
        c=(fServNR(i)+p.Hys<p.Th1) & (gNbrLTE(i)-p.Hys>p.Th2) & avL(i);
        if c, run=run+1; else, run=0; end
        if run>=need
            tb=t(i);
            tc=accessOK(lteSINR,p.accessSINR,p.accessDwell,t,tb+p.cmdLead,tb+p.cmdLead+p.T304);
            if isfinite(tc), state=2; lastSwitch=tc; departT=tc; hoTimes(end+1)=tc; retCondStart=NaN; end %#ok<AGROW>
            run=0;
        end
    else                                               % on LTE: return B2 -> NR
        cond=(fServLTE(i)+p.Hys<p.Th1) & (gNbrNR(i)-p.Hys>p.Th2) & avN(i);
        if cond && ~isfinite(retCondStart), retCondStart=t(i); end
        if ~cond, retCondStart=NaN; end
        if cond, run=run+1; else, run=0; end
        if run>=need
            tr=t(i);
            tc=accessOK(nrSINR,p.accessSINR,p.accessDwell,t,tr+p.cmdLead,tr+p.cmdLead+p.T304);
            if isfinite(tc)
                state=1; lastSwitch=tc; nRet=nRet+1; hoTimes(end+1)=tc; %#ok<AGROW>
                retTimes(end+1)=tc; %#ok<AGROW>
                if isfinite(retCondStart), retDelays(end+1)=tc-retCondStart; end %#ok<AGROW>
                if isfinite(departT) && (tc-departT)<=p.T_PP, nStrict=nStrict+1; end
            end
            run=0;
        end
    end
end
res=struct('nStrictPP',nStrict,'nRetHO',nRet,'retDelays',retDelays,'hoTimes',hoTimes);
end

% ---- local helpers ------------------------------------------------------
function tc=accessOK(x,aS,aD,t,w0,w1)
x=x(:); tc=Inf; dt=median(diff(t)); need=max(1,round(aD/dt)); run=0;
for n=1:numel(t)
    if t(n)<w0||t(n)>w1, run=0; continue; end
    if x(n)>=aS, run=run+1; else, run=0; end
    if run>=need, tc=t(n); return; end
end
end
function v=gd(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
