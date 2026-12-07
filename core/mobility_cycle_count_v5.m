function res = mobility_cycle_count_v5(nrTrigCells, lteTrig, nrAccCells, lteAcc, M)
% MOBILITY_CYCLE_COUNT_V5  Unified ground-truth mobility counter with BOTH ping-pong RATs.
% Additive successor to v4: adds the INTRA-RAT (NR->NR->NR, via intra-frequency A3) oscillation
% path alongside the INTER-RAT (NR->LTE->NR, via B2/B1), and classifies every RAPID return
% (short stay at the middle cell, <= T_PP, per TR 36.839) into one of FOUR bins:
%
%          |  A->B->A (return to the SAME cell) |  A->B->C (rapid bounce to a DIFFERENT cell)
%   -------+------------------------------------+--------------------------------------------
%   INTRA  |  intraABA  (NR1->NR2->NR1)          |  intraABC  (NR1->NR2->NR3)
%   INTER  |  interABA  (NR1->LTE->NR1)          |  interABC  (NR1->LTE->NR2)
%
% Each handover (after the first) is classified by the MIDDLE cell it just left: if the stay there
% was < T_PP it is a rapid bounce -> bin by that middle cell's RAT (LTE=>inter, NR=>intra) and by
% whether it returned to the cell before the middle (ABA) or moved on (ABC); otherwise it is
% sequential mobility (nSlow), never a ping-pong. Same status as v4: system-level ground truth, no
% AMF/MME/N26 in the count. Per-UE struct; the driver aggregates to artifacts/*.csv.
%
% nrTrigCells [N x nC], lteTrig [N x 1], nrAccCells [N x nC], lteAcc [N x 1]; M as v4 plus
% M.a3Offset_dB (intra-NR A3 offset, default 3). M.returnEvent B1/B2 governs the LTE->NR leg.
% res: intraABA,intraABC,interABA,interABC, nSlow, pingpongIntra,pingpongInter,pingpong, nHO, seq.
% ------------------------------------------------------------------------
t=M.t(:); N=numel(t); dt=median(diff(t)); need=max(1,round(M.ttt/dt)); nC=size(nrTrigCells,2);
isB1=strcmpi(M.returnEvent,'B1');
a3Off=getf(M,'a3Offset_dB',3.0); maxHO=getf(M,'maxHandovers',200); TPP=M.T_PP;
% --- measurement chains -------------------------------------------------
fNR=zeros(N,nC); gNR=zeros(N,nC); avNR=false(N,nC);
for c=1:nC
    fNR(:,c)=l3_filter(nrTrigCells(:,c),M.aL3);                       % continuous NR view (serving + intra A3)
    [mg,av,~,sm]=inter_rat_meas_gap(nrTrigCells(:,c),t,M.gapP,0,M.gapDly);
    gNR(:,c)=l3_gapfilt(mg,sm,M.aL3gap); avNR(:,c)=logical(av(:));    % gapped NR view (LTE->NR return)
end
fLTE=l3_filter(lteTrig(:),M.aL3);
[mgL,avL,~,smL]=inter_rat_meas_gap(lteTrig(:),t,M.gapP,0,M.gapDly); gLTE=l3_gapfilt(mgL,smL,M.aL3gap); avL=logical(avL(:));
lteAcc=lteAcc(:);

cur=M.servCellId;                         % >0 NR cell index; 0 = LTE
lastSwitch=t(1)-M.MTS;
Xcell=NaN; Xrat=NaN;                       % cell before the current one + its RAT (two-hop history)
Ycell=cur; Yrat=1; Yarr=t(1);             % current cell, its RAT (1=NR,0=LTE), its arrival time
runA3=0; runB2=0; runRet=0; nHO=0;
intraABA=0; intraABC=0; interABA=0; interABC=0; nSlow=0; seq=cur;

for i=1:N
  if nHO>=maxHO, break; end
  did=false; Z=NaN; ratZ=1; tc=Inf;
  if cur>0                                                           % ----- on NR cell sc
    sc=cur;
    if t(i)-lastSwitch < M.MTS, runA3=0; runB2=0; continue; end
    grow=fNR(i,:); grow(sc)=-Inf; [bv,bc]=max(grow);                 % best other NR cell (continuous)
    a3=(bv - M.Hys > fNR(i,sc) + a3Off);                             % intra-NR A3
    b2=(fNR(i,sc)+M.Hys<M.Th1) & (gLTE(i)-M.Hys>M.Th2) & avL(i);     % inter-RAT B2 -> LTE
    if a3, runA3=runA3+1; else, runA3=0; end
    if b2, runB2=runB2+1; else, runB2=0; end
    if runA3>=need
      tb=t(i); tc=access_ok(nrAccCells(:,bc),M.accessSINR,M.accessDwell,t,tb+M.cmdLead,tb+M.cmdLead+M.T304);
      if isfinite(tc), Z=bc; ratZ=1; did=true; end
      runA3=0; runB2=0;
    elseif runB2>=need
      tb=t(i); tc=access_ok(lteAcc,M.accessSINR,M.accessDwell,t,tb+M.cmdLead,tb+M.cmdLead+M.T304);
      if isfinite(tc), Z=0; ratZ=0; did=true; end
      runA3=0; runB2=0;
    end
  else                                                               % ----- on LTE: return -> best NR
    if t(i)-lastSwitch < M.MTS, runRet=0; continue; end
    grow=gNR(i,:); grow(~avNR(i,:))=-Inf; [bv,bc]=max(grow);
    if isB1, good=(bv-M.Hys>M.Th1+M.returnMargin) & avNR(i,bc);
    else,    good=(fLTE(i)+M.Hys<M.Th1) & (bv-M.Hys>M.Th2) & avNR(i,bc); end
    if good, runRet=runRet+1; else, runRet=0; end
    if runRet>=need
      tr=t(i); tc=access_ok(nrAccCells(:,bc),M.accessSINR,M.accessDwell,t,tr+M.cmdLead,tr+M.cmdLead+M.T304);
      if isfinite(tc), Z=bc; ratZ=1; did=true; end
      runRet=0;
    end
  end

  if did
    % classify the bounce X -> Y -> Z using PRE-shift history (Y = the middle cell just left).
    % INTRA-RAT requires ALL THREE cells on NR (NR1->NR2->NR3); any LTE in the triple is a
    % cross-RAT bounce (inter) -- a LTE->NR->LTE triple has an NR middle but is still inter-RAT.
    if ~isnan(Xcell)
      if (tc - Yarr) <= TPP                                          % short stay at the middle => rapid bounce
        allNR = (Xrat==1) && (Yrat==1) && (ratZ==1); aba = (Z==Xcell);
        if allNR && aba,        intraABA=intraABA+1;
        elseif allNR && ~aba,   intraABC=intraABC+1;
        elseif aba,             interABA=interABA+1;
        else,                   interABC=interABC+1; end
      else
        nSlow=nSlow+1;                                               % sequential mobility (not a ping-pong)
      end
    end
    Xcell=Ycell; Xrat=Yrat; Ycell=Z; Yrat=ratZ; Yarr=tc;            % shift two-hop history
    cur=Z; lastSwitch=tc; nHO=nHO+1; seq(end+1)=Z; %#ok<AGROW>
  end
end

res=struct('intraABA',intraABA,'intraABC',intraABC,'interABA',interABA,'interABC',interABC,'nSlow',nSlow, ...
    'pingpongIntra',intraABA+intraABC,'pingpongInter',interABA+interABC, ...
    'pingpong',intraABA+intraABC+interABA+interABC,'nHO',nHO,'seq',seq);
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
function v=getf(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
