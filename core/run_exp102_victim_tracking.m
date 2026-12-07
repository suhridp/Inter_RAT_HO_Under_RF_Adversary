function R = run_exp102_victim_tracking(opts)
% RUN_EXP102_VICTIM_TRACKING  Headline mobile threat: a jammer that CO-MOVES with its
% target UE at a standoff distance, two-band, through non-monotone edge-roam geometry.
% ------------------------------------------------------------------------
% Grounded, not assumed: the jammer trails the victim at a fixed standoff d_stand, so
% the received jammer power at the victim is P_v = EIRP - UMi_LOS(d_stand) per band, held
% for the whole pass (the tracker maintains proximity at matched/uniform speed). We sweep
% the standoff at a fixed EIRP, so each row reads "an <EIRP> jammer following you at
% <d_stand> m delivers P_v dBm and denies your escape X% of the time."
%
% Why the OLD defence breaks here (the point of the mobile threat): the jammer sits at
% the VICTIM'S RECEIVER, so EVERY same-band LTE target is jammed equally -- VTS has no
% clean alternate to select. The defended arm therefore offers the controller a second
% target that is ALSO jammed ([lteMove,lteMove]); if it still fails, reactive target
% selection is structurally defeated by a tracker -> motivates pre-position + detect.
%
% Arms (per-victim escape-denial RLF; every UE is treated as the tracked victim, so the
% population and conditional rates coincide):
%   A clean | B serv-only | C tgt-only | D both (tracked two-band) | D+def (OLD RA-BRAHC)
%
%   R = run_exp102_victim_tracking(struct('nDep',24,'nUEPerDep',20))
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
eirp=getdef(opts,'eirp_dBm',30);                                    % fixed EIRP; standoff sets P_v
standoffs=getdef(opts,'standoff_m',[20 30 50 100]);                 % trailing distance sweep
jamH=getdef(opts,'jamHeight_m',1.5);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1020000);

Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
armsOff=struct('A2',0,'A3',0); armsFull=struct('A2',1,'A3',1);

nS=numel(standoffs); nArm=5; armN={'A clean/clean','B serv-only','C tgt-only','D both (tracked)','D+def (OLD RA-BRAHC)'};
RLF=cell(nS,nArm); for si=1:nS, for ai=1:nArm, RLF{si,ai}=cell(nDep,1); end, end
PvNR=zeros(nS,1); PvLTE=zeros(nS,1);
for si=1:nS
  PvNR(si) =eirp-umi_los_pathloss(max(standoffs(si),10),fcNR ,jamH,ueH,hE);
  PvLTE(si)=eirp-umi_los_pathloss(max(standoffs(si),10),fcLTE,jamH,ueH,hE);
end

fprintf('EXP-102 victim-tracking | %d dep x %d UEs | EIRP %g dBm | standoff [%s] m | EPRE %.0f%%\n',nDep,nUE,eirp,num2str(standoffs),100*epre);
for si=1:nS, pvN=PvNR(si); pvL=PvLTE(si);
  for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+100000*si+1000*d; acc=nan(nUE,nArm);
    for u=1:nUE, uid=off+u;
      ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
      % tracker co-moves -> sustained received power P_v at the victim, per band
      servMove=atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc); lteMove=atkLTE(cfg,ue,cellLoad,pvL,true(N,1),N);
      tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
      if isfinite(tClean), ix=find(t>=tClean,1,'first'); Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6; tB2=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t); else, tB2=Inf; end
      rA =rlfHO(brahc_controller_v3(t,servClean,lteClean,tB2,P,[],armsOff ),servClean,Qout,T310,t);
      rB =rlfHO(brahc_controller_v3(t,servMove ,lteClean,tB2,P,[],armsOff ),servMove ,Qout,T310,t);
      rC =rlfHO(brahc_controller_v3(t,servClean,lteMove ,tB2,P,[],armsOff ),servClean,Qout,T310,t);
      rD =rlfHO(brahc_controller_v3(t,servMove ,lteMove ,tB2,P,[],armsOff ),servMove ,Qout,T310,t);
      % OLD defence: alternate target is ALSO at the victim's receiver -> also jammed
      rDd=rlfHO(brahc_controller_v3(t,servMove ,[lteMove,lteMove],tB2,P,[],armsFull),servMove,Qout,T310,t);
      rr=[rA rB rC rD rDd]; for ai=1:nArm, acc(u,ai)=rr(ai); end
    end
    for ai=1:nArm, c=acc(:,ai); RLF{si,ai}{d}=c(isfinite(c)); end
    fprintf('  standoff %3d m (P_v NR %.1f / LTE %.1f dBm)  dep %2d (%4.1f m/s) done\n',standoffs(si),pvN,pvL,d,sp);
  end
end

fprintf('\n VICTIM-TRACKING (per-victim escape-denial RLF %%, cluster 95%% CI; EIRP %g dBm)\n',eirp);
for si=1:nS
  fprintf('\n  standoff %3d m | P_v = %.1f dBm (NR) / %.1f dBm (LTE)\n',standoffs(si),PvNR(si),PvLTE(si));
  for ai=1:nArm, [m,lo,hi]=hb(RLF{si,ai},nBoot); fprintf('     %-20s : %5.1f [%.1f,%.1f]\n',armN{ai},100*m,100*lo,100*hi); end
  [mb,~,~]=hb(RLF{si,2},nBoot); [md,~,~]=hb(RLF{si,4},nBoot); [mdef,ldef,hdef]=hb(RLF{si,5},nBoot);
  fprintf('     D-B %+.1f pp | OLD-defence D %.1f -> %.1f%% [%.1f,%.1f] (%+.1f pp)\n',100*(md-mb),100*md,100*mdef,100*ldef,100*hdef,100*(mdef-md));
end

rows={}; for si=1:nS, for ai=1:nArm, [m,lo,hi]=hb(RLF{si,ai},nBoot); rows(end+1,:)={standoffs(si),PvNR(si),armN{ai},100*m,100*lo,100*hi}; end, end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'standoff_m','Pv_NR_dBm','arm','rlf_pct','lo','hi'}),fullfile(out,'EXP102_victim_tracking.csv'));
R=struct('rows',{rows},'nDep',nDep,'nUE',nUE,'eirp',eirp);
fprintf(['\n Read: the headline mobile threat. A tracker holds P_v at the victim for the whole pass, so escape\n'...
    ' denial (D) is potent and rises as standoff shrinks. The KEY result is D+def: the OLD RA-BRAHC, given only\n'...
    ' same-band targets (all jammed because the emitter is at the receiver), should STAY HIGH -- reactive target\n'...
    ' selection cannot beat a tracker. That is the gap the pre-position+detect defence must close. Saved EXP102.\n']);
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
