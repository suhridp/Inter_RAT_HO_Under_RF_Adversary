function R = run_exp98_clean_baseline(opts)
% RUN_EXP98_CLEAN_BASELINE  Attributes the clean (NO-attacker) handover-failure
% rate (reviewer #6: exp48 clean = 0% but exp71/62 clean ~ 16%). Runs the clean
% scenario and breaks the outcome down (SUCCESS / HOF / RLF / suppressed), and
% sweeps UE speed to test the "gap-aged inter-RAT measurement + procedure latency
% races the serving decay" hypothesis: if clean failures rise with speed, the 16%
% is a physical baseline HOF (report it), not a calibration bug.
%
%   R = run_exp98_clean_baseline(struct('nDep',8,'nUEPerDep',40))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
epreFrac=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac; cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nDep=getdef(opts,'nDep',8); nUE=getdef(opts,'nUEPerDep',40);
speedSet=getdef(opts,'speeds_mps',[5 10 15 20 25 30]);   % sweep to expose speed dependence
aL3=0.1294; gapP=0.080; gapDly=0.006; idBase=980000;
Th1=12; Th2=8; Hys=2; ttt=0.320;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
nS=numel(speedSet);
% per speed: counts of each outcome, and the fail rate
cnt=zeros(nS,5); tot=zeros(nS,1); lead=cell(nS,1);   % cols: SUCCESS HOF RLF SUPPRESSED OTHER
for s=1:nS, lead{s}=[]; end
fprintf('== EXP-98 clean (no-attacker) baseline | speeds %s m/s | %d dep x %d UE | EPRE %.0f%% ==\n',mat2str(speedSet),nDep,nUE,100*epreFrac);
for s=1:nS, sp=speedSet(s);
  for d=1:nDep, off=idBase+1000*d+100000*s;
    for u=1:nUE, uid=off+u;
      ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      serv=nrC(:,sc); lte=lteC;
      tB2=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      tot(s)=tot(s)+1;
      if ~isfinite(tB2), cnt(s,4)=cnt(s,4)+1; continue; end             % suppressed: never triggered
      HO=inter_rat_ho_procedure(t,serv,lte,tB2,P);
      tDie=sustained_lt(serv,Qout,T310,t);                             % when the serving link would die
      if isfinite(tDie)&&isfinite(tB2), lead{s}(end+1)=tDie-tB2; end   %#ok<AGROW> margin: decay vs trigger
      switch HO.outcome
        case {'SUCCESS','REDIRECT'}, cnt(s,1)=cnt(s,1)+1;
        case 'HOF',                  cnt(s,2)=cnt(s,2)+1;
        case 'RLF',                  cnt(s,3)=cnt(s,3)+1;
        otherwise,                   cnt(s,5)=cnt(s,5)+1;
      end
    end
  end
end
fprintf('\n Clean outcome breakdown vs UE speed (%% of UEs):\n');
fprintf('   speed | SUCCESS  HOF   RLF  SUPPR  OTHER | FAIL(HOF+RLF+SUPPR) | median(serv-die - B2) ms\n');
fr=zeros(nS,1);
for s=1:nS, p=100*cnt(s,:)/max(1,tot(s)); fr(s)=p(2)+p(3)+p(4);
  md=1e3*median(lead{s}(isfinite(lead{s})));
  fprintf('   %4.0f  | %6.1f %5.1f %5.1f %5.1f %5.1f | %6.1f              | %+7.0f\n',speedSet(s),p(1),p(2),p(3),p(4),p(5),fr(s),md);
end
fprintf('\n VERDICT:\n');
if fr(end)>fr(1)+5
  fprintf('  Clean failure RISES with speed (%.1f%% at %g m/s -> %.1f%% at %g m/s): the baseline HOF is PHYSICAL --\n',fr(1),speedSet(1),fr(end),speedSet(end));
  fprintf('  gap-aged inter-RAT measurement + procedure latency races the serving decay at high speed. Report the\n');
  fprintf('  clean HOF explicitly as the baseline; do NOT quote a 0%% clean rate alongside the integrated scenario.\n');
else
  fprintf('  Clean failure is flat across speed: the ~16%% is NOT speed-driven -- investigate the controller/trigger\n');
  fprintf('  config (likely a definitional or calibration difference from exp48''s controlled 2x2). Reconcile before writing.\n');
end
R=struct('speeds',speedSet(:),'outcomePct',100*cnt./max(1,tot),'failRate_pct',fr,'medianLead_ms',cellfun(@(x)1e3*median(x(isfinite(x))),lead(:)));
end

% ===== helpers (shared with exp48) ======================================
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
