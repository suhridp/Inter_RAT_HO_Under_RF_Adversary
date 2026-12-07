function R = run_exp99_scoring_diff(opts)
% RUN_EXP99_SCORING_DIFF  Isolates the source of exp71's ~16% "clean" baseline
% (reviewer #6). The clean baseline is 0% with the standard path (exp48/98); exp71
% reports ~16%. This runs the SAME clean (no-attacker) UEs through three scoring
% paths that differ only in the trigger quantity and the controller wrapper:
%   PATH-1  SINR-B2            + inter_rat_ho_procedure        (exp48/exp98 path)
%   PATH-2  calibrated RSRP-B2 + inter_rat_ho_procedure        (exp93 path)
%   PATH-3  calibrated RSRP-B2 + brahc_controller_v3 reactive  (exp71 path)
% Comparing 1 vs 2 isolates the TRIGGER QUANTITY; 2 vs 3 isolates the CONTROLLER
% WRAPPER. Whichever step jumps from 0% to ~16% is the cause.
%
%   R = run_exp99_scoring_diff(struct('nDep',8,'nUEPerDep',40))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
epreFrac=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac; cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nDep=getdef(opts,'nDep',8); nUE=getdef(opts,'nUEPerDep',40);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20 15]);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; idBase=990000;
Th1=12; Th2=8; Hys=2; ttt=0.320; needT=max(1,round(ttt/median(diff(cfg.simTime.timeVector))));
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
armsOff=struct('D0',false,'A2',false,'A3',false);
f1=cell(nDep,1); f2=cell(nDep,1); f3=cell(nDep,1); dTrig=[];
fprintf('== EXP-99 clean scoring-path diff | %d dep x %d UE | EPRE %.0f%% ==\n',nDep,nUE,100*epreFrac);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  a1=nan(nUE,1); a2=nan(nUE,1); a3=nan(nUE,1);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    serv=nrC(:,sc); lte=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    % SINR-B2
    tSINR=trig(serv,lte,aL3,aL3gap,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    if ~isfinite(tSINR), continue; end
    % calibrated RSRP-B2 (as exp71/exp93): thresholds at the clean SINR crossing
    fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
    ix=find(t>=tSINR,1); Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6;
    tRSRP=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t);
    if isfinite(tSINR)&&isfinite(tRSRP), dTrig(end+1)=1e3*(tRSRP-tSINR); end %#ok<AGROW>
    % PATH-1: SINR-B2 + procedure
    a1(u)=score(inter_rat_ho_procedure(t,serv,lte,tSINR,P),serv,Qout,T310,t);
    % PATH-2: RSRP-B2 + procedure
    a2(u)=score(inter_rat_ho_procedure(t,serv,lte,tRSRP,P),serv,Qout,T310,t);
    % PATH-3: RSRP-B2 + brahc_controller_v3 reactive
    a3(u)=score(brahc_controller_v3(t,serv,lte,tRSRP,P,[],armsOff),serv,Qout,T310,t);
  end
  f1{d}=fin(a1); f2{d}=fin(a2); f3{d}=fin(a3);
  fprintf('  dep %d done\n',d);
end
m1=100*mean(cell2mat(f1)); m2=100*mean(cell2mat(f2)); m3=100*mean(cell2mat(f3));
fprintf('\n Clean failure rate by scoring path:\n');
fprintf('   PATH-1  SINR-B2 + procedure (exp48/98)        : %5.1f%%\n',m1);
fprintf('   PATH-2  RSRP-B2 + procedure (exp93)           : %5.1f%%\n',m2);
fprintf('   PATH-3  RSRP-B2 + brahc_controller_v3 (exp71) : %5.1f%%\n',m3);
fprintf('   median (RSRP-B2 - SINR-B2) trigger offset     : %+.0f ms\n',median(dTrig));
fprintf('\n DIAGNOSIS:\n');
if m2-m1>5, fprintf('   The jump is at PATH-1->2: the RSRP-B2 trigger timing (offset above) causes the clean HOF.\n');
   fprintf('   => the ~16%% is the DO-NO-HARM COST of RTI''s RSRP trigger (RSRP lags SINR degradation), a real\n');
   fprintf('   quantity to report as such -- not a 0%% clean baseline. (Reconcile with exp93, which calibrated it to 0%%.)\n');
elseif m3-m2>5, fprintf('   The jump is at PATH-2->3: brahc_controller_v3''s reactive wrapper scores failures the plain\n');
   fprintf('   procedure does not. => the ~16%% is a CONTROLLER-WRAPPER artifact; re-score exp71''s clean arm with\n');
   fprintf('   inter_rat_ho_procedure (PATH-1/2) so the clean baseline is 0%%, consistent with exp48/93/98.\n');
else, fprintf('   All three paths agree (clean ~0%%): the exp71 16%% came from a different scenario/seed; re-check exp71.\n'); end
R=struct('path1_pct',m1,'path2_pct',m2,'path3_pct',m3,'medTrigOffset_ms',median(dTrig));
end

% ===== helpers ==========================================================
function r=score(HO,serv,Qout,T310,t)
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
r=double(strcmp(HO.outcome,'RLF') || (~ismember(HO.outcome,{'SUCCESS','REDIRECT'}) && servKilled));
end
function tt=trig(serv,lte,aL3,aL3gap,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,aL3gap);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=b2t(Ms,Mn,Th1,Th2,Hys,av,need,t)
Ms=Ms(:); Mn=Mn(:); av=logical(av(:)); entry=(Ms+Hys<Th1)&(Mn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
