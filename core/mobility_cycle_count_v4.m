function res = mobility_cycle_count_v4(nrTrigCells, lteTrig, nrAccCells, lteAcc, M)
% MOBILITY_CYCLE_COUNT_V4  Unified MULTI-CELL-NR bidirectional inter-RAT mobility counter. This is a
% SYSTEM-LEVEL GROUND-TRUTH observer of one UE's realized handover sequence; it is NOT a modeled
% network function. No AMF / MME / N26 node participates in the count -- those appear only in the
% handover PROCEDURE/latency model (inter_rat_ho_procedure, interrat_architecture_config). In a real
% deployment ping-pong/short-stay is a SON/MRO function detected from UE History Information in the
% handover signaling; here we tally ground truth directly for evaluation.
%
% RETURN-EVENT CLASSIFICATION (every LTE->NR return falls in exactly one bin, by real cell identity
% and the minimum-time-of-stay window T_PP, per 3GPP TR 36.839):
%   (1) nStrictPP   -- A->B->A : return to the SAME NR cell within T_PP  (strict cell-level ping-pong)
%   (2) nRoundTrip  -- A->B->C : return to a DIFFERENT NR cell within T_PP (rapid RAT-level round trip,
%                      an attack-induced oscillation; NR1->LTE->NR2)
%   (3) nSlowReturn -- return OUTSIDE T_PP : sequential mobility, NOT a ping-pong (counted separately
%                      so it never inflates the oscillation metric)
% The ping-pong / oscillation rate is (nStrictPP + nRoundTrip) per UE; nSlowReturn is excluded.
% ------------------------------------------------------------------------
% nrTrigCells [N x nC] : per-NR-cell TRIGGER trace (SINR or RSRP; the driver passes M.triggerQuantity)
% lteTrig     [N x 1]  : LTE trigger trace
% nrAccCells  [N x nC] : per-NR-cell ACCESS SINR (RACH viability -- always SINR, even if trigger=RSRP)
% lteAcc      [N x 1]  : LTE access SINR
% M : mobility_frozen_config (uses servCellId, Th1/Th2/Hys, ttt, returnEvent, returnMargin, MTS,
%     adaptiveMTS, recoverThresh_dB, recoverDwell_s, accessSINR, accessDwell, cmdLead, T304, T_PP,
%     aL3, aL3gap, gapP, gapDly, t).
% res : nStrictPP, nRoundTrip, nSlowReturn, nFwdHO, nRetHO, nEarlyReturn, departCells, returnCells, hoTimes.
% Storage: this per-UE struct is aggregated by the driver (sum/mean over UEs and deployments) and
% written to artifacts/*.csv; there is no database.
% ------------------------------------------------------------------------
t=M.t(:); N=numel(t); dt=median(diff(t)); need=max(1,round(M.ttt/dt)); nC=size(nrTrigCells,2);
isB1=strcmpi(M.returnEvent,'B1'); adapt=logical(M.adaptiveMTS);
recNeed=max(1,round(M.recoverDwell_s/dt));
% --- measurement chains -------------------------------------------------
fNR=zeros(N,nC); gNR=zeros(N,nC); avNR=false(N,nC);
for c=1:nC
    fNR(:,c)=l3_filter(nrTrigCells(:,c),M.aL3);                       % continuous serving view
    [mg,av,~,sm]=inter_rat_meas_gap(nrTrigCells(:,c),t,M.gapP,0,M.gapDly);
    gNR(:,c)=l3_gapfilt(mg,sm,M.aL3gap); avNR(:,c)=logical(av(:));    % gapped neighbour view (return)
end
fLTE=l3_filter(lteTrig(:),M.aL3);
[mgL,avL,~,smL]=inter_rat_meas_gap(lteTrig(:),t,M.gapP,0,M.gapDly); gLTE=l3_gapfilt(mgL,smL,M.aL3gap); avL=logical(avL(:));
lteAcc=lteAcc(:);

state=1; sc=M.servCellId; lastSwitch=t(1)-M.MTS; run=0; recRun=0; departT=NaN; departCell=sc;
nStrict=0; nRound=0; nSlow=0; nFwd=0; nRet=0; nEarly=0; departCells=[]; returnCells=[]; hoTimes=[];
for i=1:N
  if state==1                                                        % ----- on NR (cell sc): forward B2 -> LTE
    if t(i)-lastSwitch < M.MTS, run=0; continue; end
    c=(fNR(i,sc)+M.Hys<M.Th1) & (gLTE(i)-M.Hys>M.Th2) & avL(i);
    if c, run=run+1; else, run=0; end
    if run>=need
      tb=t(i); tc=access_ok(lteAcc,M.accessSINR,M.accessDwell,t,tb+M.cmdLead,tb+M.cmdLead+M.T304);
      if isfinite(tc), state=2; nFwd=nFwd+1; lastSwitch=tc; departT=tc; departCell=sc;
        departCells(end+1)=sc; hoTimes(end+1)=tc; end %#ok<AGROW>
      run=0;
    end
  else                                                               % ----- on LTE: return -> best NR cell
    % pick the strongest NR cell on the gapped neighbour view
    grow=gNR(i,:); grow(~avNR(i,:))=-Inf; [~,bc]=max(grow); bestVal=gNR(i,bc);
    if isB1, good=(bestVal-M.Hys>M.Th1+M.returnMargin) & avNR(i,bc);          % B1 absolute recovery
    else,    good=(fLTE(i)+M.Hys<M.Th1) & (bestVal-M.Hys>M.Th2) & avNR(i,bc); % B2 symmetric
    end
    % adaptive early return: NR target sustained above recoverThresh lifts the MTS stay timer
    if adapt && avNR(i,bc) && bestVal>M.recoverThresh_dB, recRun=recRun+1; else, recRun=0; end
    recovered = adapt && (recRun>=recNeed);
    allowReturn = (t(i)-lastSwitch >= M.MTS) || recovered;
    if ~allowReturn, run=0; continue; end
    if good, run=run+1; else, run=0; end
    if run>=need
      tr=t(i); tc=access_ok(nrAccCells(:,bc),M.accessSINR,M.accessDwell,t,tr+M.cmdLead,tr+M.cmdLead+M.T304);
      if isfinite(tc)
        if recovered && (t(i)-lastSwitch < M.MTS), nEarly=nEarly+1; end     % returned before MTS via adaptive rule
        state=1; sc=bc; nRet=nRet+1; lastSwitch=tc; returnCells(end+1)=bc; hoTimes(end+1)=tc; %#ok<AGROW>
        if isfinite(departT) && (tc-departT)<=M.T_PP                      % within the ping-pong window
          if bc==departCell, nStrict=nStrict+1;                           % A->B->A : strict ping-pong
          else,              nRound=nRound+1;  end                        % A->B->C : rapid RAT round trip
        else, nSlow=nSlow+1; end                                         % outside T_PP : sequential mobility
      end
      run=0;
    end
  end
end
res=struct('nStrictPP',nStrict,'nRoundTrip',nRound,'nSlowReturn',nSlow,'nFwdHO',nFwd,'nRetHO',nRet,'nEarlyReturn',nEarly, ...
    'pingpong',nStrict+nRound, ...                                        % rapid oscillations (A->B->A + A->B->C)
    'departCells',departCells,'returnCells',returnCells,'hoTimes',hoTimes);
end

% ===== helpers ===========================================================
function tc=access_ok(x,thr,dwell,t,t0,t1)
x=x(:); tc=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t)
  if t(n)<t0, continue; end, if t(n)>t1, break; end
  if x(n)>=thr, run=run+1; else, run=0; end, if run>=need, tc=t(n); return; end
end
end
function F=l3_gapfilt(Mg,sm,a)
Mg=Mg(:); sm=logical(sm(:)); F=nan(numel(Mg),1); st=NaN;
for n=1:numel(Mg), if sm(n)&&isfinite(Mg(n)), if isnan(st), st=Mg(n); else, st=(1-a)*st+a*Mg(n); end, end, F(n)=st; end
end
