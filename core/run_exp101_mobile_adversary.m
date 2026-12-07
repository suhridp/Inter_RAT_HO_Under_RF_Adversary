function R = run_exp101_mobile_adversary(opts)
% RUN_EXP101_MOBILE_ADVERSARY  Re-establish the escape-denial headline under the NEW
% mobile threat model: a SINGLE roaming, uniform-speed, two-band jammer with unbounded
% EIRP but a finite (geometry-driven) footprint, vs non-monotone edge-roam UEs.
% ------------------------------------------------------------------------
% What changes from exp100: the attacker is no longer a fixed received-power scalar.
% One emitter per deployment roams the cluster (w2_jammer_trajectory); its received
% power at each UE is EIRP - UMi-LOS(jammer_pos(t) -> ue_pos(t)) per band
% (jammer_rx_power), and the attacked SINR is the EXACT two-call interpolation
% (apply_moving_jammer): 1/SINR(t) = 1/SINR_clean + g(t)*(1/SINR_peak - 1/SINR_clean),
% g(t) = P_rx(t)/P_ref linear. No on/off mask: the footprint waxes/wanes by geometry.
% EIRP is SWEPT with NO cap (unbounded budget); a larger EIRP widens the footprint
% (more reach) but is louder. RSRP stays attack-invariant (keystone), so the RSRP-B2
% foundation tB2 is computed on the clean RSRP exactly as in exp71/exp100.
%
% Arms (escape-denial RLF, population = over all UEs; conditional = crossers only):
%   A clean/clean | B serv-only(mobile NR) | C tgt-only(mobile LTE) | D both(mobile 2-band)
%   D+def = CURRENT RA-BRAHC (multi-target) -- a REFERENCE only; the mobile-aware
%           pre-position+detect defence is built next (this shows what the OLD defence
%           does against the moving jammer, where reactive VTS is expected to weaken).
% Diagnostics: footprint fraction (time the jammer is within P_ref of the UE),
%   escape-need, and escape-window overlap (does the footprint cover [tB2, tB2+budget]?)
%   -- the pursuit-geometry signature.
%
%   R = run_exp101_mobile_adversary(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261127),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1);
cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;

nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);         % NEW speed set
eirps=getdef(opts,'eirp_dBm',[0 10 20 30 40]);                       % unbounded sweep, no cap
jamSpeed=getdef(opts,'jamSpeed_mps',15); jamH=getdef(opts,'jamHeight_m',1.5);
Pref=getdef(opts,'Pref_dBm',-50); escBudget=getdef(opts,'escapeBudget_s',0.5);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1010000);

Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m;
fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
armsOff=struct('A2',0,'A3',0); armsFull=struct('A2',1,'A3',1);

nE=numel(eirps); nArm=5; armN={'A clean/clean','B serv-only','C tgt-only','D both (undef)','D+def (OLD RA-BRAHC)'};
RLFp=cell(nE,nArm); RLFc=cell(nE,nArm); FOOT=cell(nE,1); NEED=cell(nE,1); OVL=cell(nE,1);
for ei=1:nE, for ai=1:nArm, RLFp{ei,ai}=cell(nDep,1); RLFc{ei,ai}=cell(nDep,1); end, FOOT{ei}=cell(nDep,1); NEED{ei}=cell(nDep,1); OVL{ei}=cell(nDep,1); end

fprintf('EXP-101 mobile adversary | %d dep x %d UEs | jammer speed %g m/s | EIRP sweep [%s] dBm | EPRE %.0f%%\n',...
    nDep,nUE,jamSpeed,num2str(eirps),100*epre);
for ei=1:nE, eirp=eirps(ei);
  for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+100000*ei+1000*d;
    jam=w2_jammer_trajectory(cfg,off,struct('speed_mps',jamSpeed,'height_m',jamH));  % ONE roaming jammer, shared by the deployment
    foot_d=nan(nUE,1); need_d=nan(nUE,1); ovl_d=nan(nUE,1); accP=nan(nUE,nArm); accC=nan(nUE,nArm);
    for u=1:nUE, uid=off+u;
      ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
      % mobile jammer received power per band, then exact moving-jammer SINR
      prxNR =jammer_rx_power(eirp,jam.position_m,ue.position_m,fcNR ,jamH,ueH,hE);
      prxLTE=jammer_rx_power(eirp,jam.position_m,ue.position_m,fcLTE,jamH,ueH,hE);
      gNR=10.^((prxNR-Pref)/10); gLTE=10.^((prxLTE-Pref)/10);
      servPeak=atkNR(cfg,ue,cellLoad,Pref,true(N,1),sc); ltePeak=atkLTE(cfg,ue,cellLoad,Pref,true(N,1),N);
      servMove=apply_moving_jammer(servClean,servPeak,gNR); lteMove=apply_moving_jammer(lteClean,ltePeak,gLTE);
      % RSRP-B2 foundation (attack-invariant), as exp71/exp100
      tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt); needsEscape=isfinite(tClean); need_d(u)=double(needsEscape);
      fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
      if needsEscape, ix=find(t>=tClean,1,'first'); Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6; tB2=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t); else, tB2=Inf; end
      % diagnostics: in-footprint (NR band at/above reference), escape-window overlap
      inFoot=prxNR>=Pref; foot_d(u)=mean(inFoot);
      if isfinite(tB2), w0=find(t>=tB2,1,'first'); w1=find(t>=tB2+escBudget,1,'first'); if isempty(w1), w1=N; end, ovl_d(u)=double(any(inFoot(w0:w1))); end
      % arms
      rA   =rlfHO(brahc_controller_v3(t,servClean,lteClean,tB2,P,[],armsOff ),servClean,Qout,T310,t);
      rB   =rlfHO(brahc_controller_v3(t,servMove ,lteClean,tB2,P,[],armsOff ),servMove ,Qout,T310,t);
      rC   =rlfHO(brahc_controller_v3(t,servClean,lteMove ,tB2,P,[],armsOff ),servClean,Qout,T310,t);
      rD   =rlfHO(brahc_controller_v3(t,servMove ,lteMove ,tB2,P,[],armsOff ),servMove ,Qout,T310,t);
      rDd  =rlfHO(brahc_controller_v3(t,servMove ,[lteMove,lteClean],tB2,P,[],armsFull),servMove,Qout,T310,t);
      rr=[rA rB rC rD rDd];
      for ai=1:nArm, accP(u,ai)=rr(ai); if needsEscape, accC(u,ai)=rr(ai); end, end
    end
    FOOT{ei}{d}=foot_d(isfinite(foot_d)); NEED{ei}{d}=need_d(isfinite(need_d)); OVL{ei}{d}=ovl_d(isfinite(ovl_d));
    for ai=1:nArm, cp=accP(:,ai); RLFp{ei,ai}{d}=cp(isfinite(cp)); cc=accC(:,ai); RLFc{ei,ai}{d}=cc(isfinite(cc)); end
    fprintf('  EIRP %3d dBm  dep %2d (%4.1f m/s) done\n',eirp,d,sp);
  end
end

fprintf('\n MOBILE ADVERSARY vs EIRP (escape-denial RLF %%, cluster 95%% CI; jammer %g m/s)\n',jamSpeed);
for ei=1:nE
  ft=100*mean(cell2mat(FOOT{ei})); nd=100*mean(cell2mat(NEED{ei})); ov=100*mean(cell2mat(OVL{ei}));
  fprintf('\n  EIRP %3d dBm | in-footprint %.1f%% of time | escape-need %.1f%% | window-overlap %.1f%% of crossers\n',eirps(ei),ft,nd,ov);
  for ai=1:nArm, [mp,lp,hp]=hb(RLFp{ei,ai},nBoot); [mc,lc,hc]=hb(RLFc{ei,ai},nBoot);
    fprintf('     %-20s : pop %5.1f [%.1f,%.1f]   cond %5.1f [%.1f,%.1f]\n',armN{ai},100*mp,100*lp,100*hp,100*mc,100*lc,100*hc);
  end
  [mb,~,~]=hb(RLFp{ei,2},nBoot); [md,~,~]=hb(RLFp{ei,4},nBoot); [mdef,~,~]=hb(RLFp{ei,5},nBoot);
  fprintf('     D-B %+.1f pp (escape-denial isolation) | OLD-defence D %.1f -> %.1f%% (%+.1f pp)\n',100*(md-mb),100*md,100*mdef,100*(mdef-md));
end

rows={};
for ei=1:nE, for ai=1:nArm, [mp,lp,hp]=hb(RLFp{ei,ai},nBoot); rows(end+1,:)={eirps(ei),armN{ai},100*mp,100*lp,100*hp}; end, end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'eirp_dBm','arm','rlf_pct','lo','hi'}),fullfile(out,'EXP101_mobile_adversary.csv'));
R=struct('rows',{rows},'nDep',nDep,'nUE',nUE,'jamSpeed',jamSpeed);
fprintf(['\n Read: one roaming finite-footprint jammer. Population RLF should rise with EIRP (wider footprint =\n'...
    ' more reach) and track the window-overlap fraction (pursuit geometry: denial needs the footprint to cover\n'...
    ' the escape window). Contrast with exp100 (every UE jammed): a single mobile emitter trades reach for\n'...
    ' mobility. Where OLD-defence D+def stays high, reactive VTS is failing against the moving footprint ->\n'...
    ' motivates the pre-position+detect defence. Saved EXP101.\n']);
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
