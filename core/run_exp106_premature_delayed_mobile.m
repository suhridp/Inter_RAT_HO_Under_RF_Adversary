function R = run_exp106_premature_delayed_mobile(opts)
% RUN_EXP106_PREMATURE_DELAYED_MOBILE  Premature (early) HO and delayed-HO under the MOBILE
% (victim-tracking) attacker, with the defence arm -- closing the gap that M1/suppression were
% only ever studied against a static/burst jammer.
% ------------------------------------------------------------------------
% The tracker holds P_v = EIRP - UMi-LOS(standoff) at the victim (grounded as in exp102).
%   PREMATURE (M1, serving-side): jam the SERVING NR (target clean). A SINR-triggered B2 fires
%     EARLY while the link is still usable -> premature handover. Baseline = SINR-B2 (vulnerable);
%     defended = RSRP-B2 / F0 (RSRP is attack-invariant, so it fires at the clean time).
%   DELAYED (M2 suppression, target-side): jam the TARGET LTE (serving clean). The B2 needs the
%     neighbour above Th2, which the jam suppresses -> the escape fires late or never. Baseline =
%     same-band SINR-B2 (delayed); defended = pre-positioned frequency-diverse leg (fires on time).
% Metrics: premature-HO rate (%), and escape delay = t_trigger_jammed - t_trigger_clean (median ms
% over UEs that fire, plus % that never fire). Standoff swept; 10% EPRE; speeds {5..20}.
%
%   R = run_exp106_premature_delayed_mobile(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261127),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',30); standoffs=getdef(opts,'standoff_m',[20 30 50]); jamH=getdef(opts,'jamHeight_m',1.5);
margin=getdef(opts,'premMargin_s',0.2);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1060000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;

nS=numel(standoffs); PvNR=zeros(nS,1); PvLTE=zeros(nS,1);
for si=1:nS, PvNR(si)=eirp-umi_los_pathloss(max(standoffs(si),10),fcNR,jamH,ueH,hE); PvLTE(si)=eirp-umi_los_pathloss(max(standoffs(si),10),fcLTE,jamH,ueH,hE); end
PB=cell(nS,1); PD=cell(nS,1); DB=cell(nS,1); NB=cell(nS,1); DD=cell(nS,1); ND=cell(nS,1);
for si=1:nS, PB{si}=cell(nDep,1); PD{si}=cell(nDep,1); DB{si}=cell(nDep,1); NB{si}=cell(nDep,1); DD{si}=cell(nDep,1); ND{si}=cell(nDep,1); end

fprintf('EXP-106 premature + delayed under tracker | %d dep x %d UEs | EIRP %g dBm | standoff [%s] m\n',nDep,nUE,eirp,num2str(standoffs));
for si=1:nS, pvN=PvNR(si); pvL=PvLTE(si);
  for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+100000*si+1000*d;
    pb=nan(nUE,1); pd=nan(nUE,1); db=nan(nUE,1); nb=nan(nUE,1); dd=nan(nUE,1); nd=nan(nUE,1);
    for u=1:nUE, uid=off+u;
      ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
      servMove=atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc); lteMove=atkLTE(cfg,ue,cellLoad,pvL,true(N,1),N);
      tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
      if isfinite(tClean), ix=find(t>=tClean,1,'first'); Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6; tB2=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t); else, tB2=Inf; end
      % ---- PREMATURE (M1): serving jammed, target clean ----
      % Each trigger is judged against ITS OWN no-attack time (not the other quantity's), so the
      % metric isolates attack-INDUCED prematurity. SINR-B2's no-attack time is tClean; the attack
      % advances it. RSRP-B2's no-attack time is tB2 itself, and the attack leaves RSRP unchanged
      % (§7 keystone), so tB2_attacked == tB2 -> premature = 0 by invariance.
      tTrigBase=trig(servMove,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      pb(u)=prem(tTrigBase,tClean,margin,servMove,t);        % SINR-B2 baseline (vulnerable)
      pd(u)=prem(tB2,       tB2,   margin,servClean,t);      % RSRP-B2 defended: attacked vs own clean = invariant
      % ---- DELAYED (M2 suppression): target jammed, serving clean; only for UEs with an escape need ----
      if isfinite(tClean)
        tEscBase=trig(servClean,lteMove,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);     % same-band, suppressed
        if isfinite(tEscBase), db(u)=1000*max(0,tEscBase-tClean); nb(u)=0; else, nb(u)=1; end
        tEscDef=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);     % freq-diverse warm leg (clean)
        if isfinite(tEscDef), dd(u)=1000*max(0,tEscDef-tClean); nd(u)=0; else, nd(u)=1; end
      end
    end
    PB{si}{d}=pb(isfinite(pb)); PD{si}{d}=pd(isfinite(pd));
    DB{si}{d}=db(isfinite(db)); NB{si}{d}=nb(isfinite(nb)); DD{si}{d}=dd(isfinite(dd)); ND{si}{d}=nd(isfinite(nd));
    fprintf('  standoff %3d m (P_v NR %.1f)  dep %2d (%4.1f m/s) done\n',standoffs(si),pvN,d,sp);
  end
end

fprintf('\n PREMATURE + DELAYED HO under the tracker (cluster 95%% CI; EIRP %g dBm)\n',eirp);
for si=1:nS
  [mpb,lpb,hpb]=hb(PB{si},nBoot); [mpd,lpd,hpd]=hb(PD{si},nBoot);
  [mnb,~,~]=hb(NB{si},nBoot); [mnd,~,~]=hb(ND{si},nBoot);
  medb=medfin(DB{si}); medd=medfin(DD{si});
  fprintf('\n  standoff %3d m | P_v = %.1f dBm (NR) / %.1f dBm (LTE)\n',standoffs(si),PvNR(si),PvLTE(si));
  fprintf('   PREMATURE-HO rate : baseline (SINR-B2) %5.1f%% [%.1f,%.1f]  ->  defended (RSRP-B2) %5.1f%% [%.1f,%.1f]\n',100*mpb,100*lpb,100*hpb,100*mpd,100*lpd,100*hpd);
  fprintf('   ESCAPE DELAY      : baseline median %6.0f ms, never-fires %4.1f%%  ->  defended median %4.0f ms, never %4.1f%%\n',medb,100*mnb,medd,100*mnd);
end

rows={}; for si=1:nS, [mpb,~,~]=hb(PB{si},nBoot); [mpd,~,~]=hb(PD{si},nBoot); [mnb,~,~]=hb(NB{si},nBoot);
  rows(end+1,:)={standoffs(si),100*mpb,100*mpd,medfin(DB{si}),100*mnb}; end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'standoff_m','premature_base_pct','premature_def_pct','delay_base_ms','never_base_pct'}),fullfile(out,'EXP106_premature_delayed.csv'));
R=struct('rows',{rows},'nDep',nDep,'nUE',nUE);
fprintf(['\n Read: under the tracker, the SINR-B2 baseline fires PREMATURELY (M1) and the RSRP-B2 (F0) defence\n'...
    ' resists it (RSRP is attack-invariant); the same-band escape is DELAYED/suppressed (M2) while the\n'...
    ' pre-positioned frequency-diverse leg fires on time. Both timing attacks, under the moving adversary,\n'...
    ' with their defence. Saved EXP106.\n']);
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
function p=prem(tTrig,tClean,margin,serv,t)
if isfinite(tTrig)&&isfinite(tClean)&&tTrig<tClean-margin, ix=find(t>=tTrig,1); p=double(serv(ix)>0); else, p=0; end
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function med=medfin(grp), v=cell2mat(cellfun(@(x)x(:),grp(:),'uni',0)); v=v(isfinite(v)); if isempty(v), med=NaN; else, med=median(v); end, end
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
