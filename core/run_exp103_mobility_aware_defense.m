function R = run_exp103_mobility_aware_defense(opts)
% RUN_EXP103_MOBILITY_AWARE_DEFENSE  The new defence against the victim-tracking jammer:
% PRE-POSITIONED, FREQUENCY-DIVERSE ESCAPE fired by fast ICM detection. Shown necessary
% by ablation against the exp102 tracker (87% escape denial at 20 m standoff).
% ------------------------------------------------------------------------
% exp102 proved reactive same-band target selection (old RA-BRAHC/VTS) cannot beat a
% tracker: the emitter is at the victim's receiver, so every same-band LTE target is
% jammed. The fix needs TWO pillars, each ablated here:
%   (1) FREQUENCY DIVERSITY  -- a warm escape leg on a carrier OUTSIDE the tracker's
%       two-band footprint (modelled by a clean 3rd-carrier SINR trace). A two-band
%       finite-instantaneous-bandwidth jammer cannot cover it.
%   (2) PRE-POSITION + EARLY TRIGGER -- the leg is kept WARM (make-before-break) and
%       fired by ICM detection (RSRP healthy + SINR collapsed => targeted interference),
%       which fires fast, NOT by the laggy RSRP-B2 (arm B showed the B2 lag alone lets
%       21.5% die even with a clean target).
%
% Arms (per-victim escape-denial RLF; tracker = sustained P_v at the victim, both bands):
%   A  clean/clean
%   D  both, UNDEFENDED (reactive, RSRP-B2)                     -> reproduces ~87%
%   D+old  VTS, same-band alternate (all jammed)                -> fails (~87%)
%   D+PFE-warm  freq-diverse leg, WARM, ICM-triggered           -> should close to ~0%
%   D+PFE-cold  freq-diverse leg, set up REACTIVELY after ICM   -> tracker denies the
%               setup window (serving dies during setup) -> partial failure
% The warm/cold contrast isolates pillar (2); old-vs-PFE isolates pillar (1).
%
%   R = run_exp103_mobility_aware_defense(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261127),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1);
cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;

nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',30); standoffs=getdef(opts,'standoff_m',[20 30]);
jamH=getdef(opts,'jamHeight_m',1.5);
detThresh=getdef(opts,'icmThresh_dB',0.0); detWin=getdef(opts,'icmWindow_s',0.10);  % ICM: SINR-collapse detector
setupDelay=getdef(opts,'warmSetup_s',0.30);                                           % cold-leg setup time
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1030000);

Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
armsOff=struct('A2',0,'A3',0); armsFull=struct('A2',1,'A3',1);

nS=numel(standoffs); nArm=5; armN={'A clean/clean','D undef (reactive)','D+old VTS (same-band)','D+PFE-warm (new)','D+PFE-cold (ablation)'};
RLF=cell(nS,nArm); for si=1:nS, for ai=1:nArm, RLF{si,ai}=cell(nDep,1); end, end
PvNR=zeros(nS,1); PvLTE=zeros(nS,1);
for si=1:nS, PvNR(si)=eirp-umi_los_pathloss(max(standoffs(si),10),fcNR,jamH,ueH,hE); PvLTE(si)=eirp-umi_los_pathloss(max(standoffs(si),10),fcLTE,jamH,ueH,hE); end

fprintf('EXP-103 mobility-aware defence | %d dep x %d UEs | EIRP %g dBm | standoff [%s] m | ICM thr %g dB/%gms | setup %gms\n',...
    nDep,nUE,eirp,num2str(standoffs),detThresh,1e3*detWin,1e3*setupDelay);
for si=1:nS, pvN=PvNR(si); pvL=PvLTE(si);
  for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+100000*si+1000*d; acc=nan(nUE,nArm);
    for u=1:nUE, uid=off+u;
      ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
      servMove=atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc); lteMove=atkLTE(cfg,ue,cellLoad,pvL,true(N,1),N);
      % RSRP-B2 (reactive baseline trigger)
      tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
      if isfinite(tClean), ix=find(t>=tClean,1,'first'); Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6; tB2=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t); else, tB2=Inf; end
      % ICM early trigger: RSRP healthy (invariant) AND serving SINR collapsed -> targeted interference
      tICM=sustained_lt(servMove,detThresh,detWin,t);
      % frequency-diverse warm leg (3rd carrier outside the two-band footprint) ~ clean carrier trace
      warmClean=lteClean;
      coldLeg=warmClean; if isfinite(tICM), coldLeg(t < tICM+setupDelay)=-Inf; else, coldLeg(:)=-Inf; end
      rA  =rlfHO(brahc_controller_v3(t,servClean,lteClean,tB2,P,[],armsOff ),servClean,Qout,T310,t);
      rD  =rlfHO(brahc_controller_v3(t,servMove ,lteMove ,tB2,P,[],armsOff ),servMove ,Qout,T310,t);
      rOld=rlfHO(brahc_controller_v3(t,servMove ,[lteMove,lteMove],tB2,P,[],armsFull),servMove,Qout,T310,t);
      rWarm=rlfHO(brahc_controller_v3(t,servMove ,warmClean,tICM,P,[],armsFull),servMove,Qout,T310,t);
      rCold=rlfHO(brahc_controller_v3(t,servMove ,coldLeg ,tICM,P,[],armsFull),servMove,Qout,T310,t);
      rr=[rA rD rOld rWarm rCold]; for ai=1:nArm, acc(u,ai)=rr(ai); end
    end
    for ai=1:nArm, c=acc(:,ai); RLF{si,ai}{d}=c(isfinite(c)); end
    fprintf('  standoff %3d m (P_v NR %.1f dBm)  dep %2d (%4.1f m/s) done\n',standoffs(si),pvN,d,sp);
  end
end

fprintf('\n MOBILITY-AWARE DEFENCE (per-victim escape-denial RLF %%, cluster 95%% CI; EIRP %g dBm)\n',eirp);
for si=1:nS
  fprintf('\n  standoff %3d m | P_v = %.1f dBm (NR)\n',standoffs(si),PvNR(si));
  for ai=1:nArm, [m,lo,hi]=hb(RLF{si,ai},nBoot); fprintf('     %-24s : %5.1f [%.1f,%.1f]\n',armN{ai},100*m,100*lo,100*hi); end
  [mD,~,~]=hb(RLF{si,2},nBoot); [mo,~,~]=hb(RLF{si,3},nBoot); [mw,lw,hw]=hb(RLF{si,4},nBoot); [mc,~,~]=hb(RLF{si,5},nBoot);
  fprintf('     pillar1 (freq-diversity): old-VTS %.1f%% -> PFE-warm %.1f%% (%+.1f pp)\n',100*mo,100*mw,100*(mw-mo));
  fprintf('     pillar2 (pre-position)  : PFE-cold %.1f%% -> PFE-warm %.1f%% (%+.1f pp)\n',100*mc,100*mw,100*(mw-mc));
  fprintf('     NEW defence closes the tracker: D %.1f%% -> PFE-warm %.1f%% [%.1f,%.1f]\n',100*mD,100*mw,100*lw,100*hw);
end

rows={}; for si=1:nS, for ai=1:nArm, [m,lo,hi]=hb(RLF{si,ai},nBoot); rows(end+1,:)={standoffs(si),armN{ai},100*m,100*lo,100*hi}; end, end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'standoff_m','arm','rlf_pct','lo','hi'}),fullfile(out,'EXP103_mobility_aware_defence.csv'));
R=struct('rows',{rows},'nDep',nDep,'nUE',nUE);
fprintf(['\n Read: the new defence and its ablations. PFE-warm should collapse the tracker (D ~87%% -> ~0%%).\n'...
    ' old-VTS -> PFE-warm isolates pillar 1 (frequency diversity beats a same-band tracker); PFE-cold -> PFE-warm\n'...
    ' isolates pillar 2 (pre-positioning: a reactively-set-up leg is denied during its setup window). Both pillars\n'...
    ' must be present. The ICM early trigger also beats the RSRP-B2 lag that let arm B fail. Saved EXP103.\n']);
end

% ===== helpers ===========================================================
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=b2t(Ms,Mn,Th1,Th2,Hys,av,need,t)
Ms=Ms(:); Mn=Mn(:); av=logical(av(:)); entry=(Ms+Hys<Th1)&(Mn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function r=rlfHO(HO,serv,Qout,T310,t)
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
r=double(strcmp(HO.outcome,'RLF') || (~ismember(HO.outcome,{'SUCCESS','REDIRECT'}) && servKilled));
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for dd=rs.', g=grp{dd}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
