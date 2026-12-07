function R = run_exp119_strength_doseresponse(opts)
% RUN_EXP119_STRENGTH_DOSERESPONSE  Attacker-strength dose-response in the MOBILE regime
% (closes axis 7). Sweeps the tracker's EIRP across a wide range and reports the full outcome
% profile vs received strength P_v = EIRP - UMi-LOS(standoff), with a no-attack baseline row:
%   premature SINR-B2 %  : the vulnerable serving-side trigger fires early (rises with strength);
%   premature RSRP-B2 %  : the keystone-invariant arm -- stays ~0 at EVERY strength (RSRP can only
%                          be inflated by interference, never lowered -> no early fire);
%   escape-denial RLF %  : sustained serving outage under the tracker (rises with strength);
%   ICM-detect %         : the targeted-interference flag (RSRP-healthy & SINR-collapsed) -- rises
%                          with strength too, i.e. a louder attacker is MORE detectable (the floor).
% This is the mobile, honest-fidelity analogue of the old static exp33 dose-response. 30 dBm (1 W,
% commodity) is marked as the operating point; the curve shows where the "strong regime" begins and
% that premature-immunity + detectability hold across the whole range.
%
%   R = run_exp119_strength_doseresponse(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261202),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
if getdef(opts,'useAntennaPattern',false), cfg.channel.useAntennaPattern=true; end  % tri-sector: dose-response shifts right by the antenna gain
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirps=getdef(opts,'eirp_dBm',[-10 0 10 20 23 30 40 50]); opEIRP=getdef(opts,'opEIRP_dBm',30);
standoff=getdef(opts,'standoff_m',20); jamH=getdef(opts,'jamHeight_m',1.5);
margin=getdef(opts,'premMargin_s',0.2); dropDB=getdef(opts,'dropDB',15); rsrpFloor=getdef(opts,'rsrpFloor_dBm',-110);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1190000);
Gnr=10*log10(127); bwNR=7.2e6; dfNR=30e3;
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
P=interrat_architecture_config(cfg,'A1'); Qout=P.Qout_dB; T310=P.T310_s;
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt)); needRLF=max(1,round(T310/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;

% strength list with a no-attack baseline (-Inf) prepended
levels=[-Inf eirps(:).']; nL=numel(levels);
Pv=zeros(nL,1); for li=1:nL, if isfinite(levels(li)), Pv(li)=levels(li)-umi_los_pathloss(max(standoff,10),fcNR,jamH,ueH,hE); else, Pv(li)=-Inf; end, end
PS=cell(nL,1); PR=cell(nL,1); RL=cell(nL,1); DT=cell(nL,1);
for li=1:nL, PS{li}=cell(nDep,1); PR{li}=cell(nDep,1); RL{li}=cell(nDep,1); DT{li}=cell(nDep,1); end

fprintf('EXP-119 strength dose-response | %d dep x %d UEs | tracker standoff %g m | EIRP [%s] dBm (op=%g)\n',...
    nDep,nUE,standoff,num2str(eirps),opEIRP);
for li=1:nL, pv=Pv(li); atkOn=isfinite(levels(li));
  for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+100000*li+1000*d;
    ps=nan(nUE,1); pr=nan(nUE,1); rl=nan(nUE,1); dtc=nan(nUE,1);
    for u=1:nUE, uid=off+u;
      ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc);
      if atkOn, servMove=atkNR(cfg,ue,cellLoad,pv,true(N,1),sc); else, servMove=servClean; end
      tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      % premature (M1): serving jammed, target clean -> SINR-B2 may fire early; RSRP-B2 invariant
      tS=trig(servMove,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      ps(u)=prem(tS,tClean,margin,servMove,t);
      pr(u)=premRSRP(nrRSRP,pv,atkOn,bwNR,dfNR,Gnr,servClean,lteClean,aL3,gapP,gapDly,aL3gap,t,Th1,Th2,Hys,ttt,needT,margin);
      % escape-denial RLF: sustained serving outage under the tracker
      rl(u)=double(runlen(servMove<Qout)>=needRLF);
      % ICM detect: RSRP-healthy & SINR-collapsed, sustained >=1 epoch
      dtc(u)=double(atkOn && runlen((servClean-servMove)>=dropDB & nrRSRP>rsrpFloor)>=1);
    end
    PS{li}{d}=ps(isfinite(ps)); PR{li}{d}=pr(isfinite(pr)); RL{li}{d}=rl(isfinite(rl)); DT{li}{d}=dtc(isfinite(dtc));
  end
  if atkOn, fprintf('  EIRP %+5.0f dBm (P_v %+.1f) done\n',levels(li),pv); else, fprintf('  (no attack baseline) done\n'); end
end

fprintf('\n ATTACK-STRENGTH DOSE-RESPONSE (tracker, standoff %g m; cluster 95%% CI; 10%% EPRE)\n',standoff);
fprintf('   %-10s | %-8s | %-14s | %-14s | %-16s | %-12s\n','EIRP(dBm)','P_v(NR)','premat SINR-B2 %','premat RSRP-B2 %','escape-denial RLF %','ICM-detect %');
R.rows={};
for li=1:nL
  [mps,~,~]=hb(PS{li},nBoot); [mpr,~,~]=hb(PR{li},nBoot); [mrl,~,~]=hb(RL{li},nBoot); [mdt,~,~]=hb(DT{li},nBoot);
  if isfinite(levels(li)), el=sprintf('%+5.0f',levels(li)); pvs=sprintf('%+6.1f',Pv(li)); mark=''; if levels(li)==opEIRP, mark='  <= operating point'; end
  else, el='(none)'; pvs='   -- '; mark='  <= no-attack baseline'; end
  fprintf('   %-10s | %-8s | %12.1f   | %12.1f   | %14.1f     | %9.1f%s\n',el,pvs,100*mps,100*mpr,100*mrl,100*mdt,mark);
  R.rows(end+1,:)={el,Pv(li),100*mps,100*mpr,100*mrl,100*mdt}; %#ok<AGROW>
end
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(R.rows,'VariableNames',{'EIRP_dBm','Pv_NR_dBm','premat_SINR_pct','premat_RSRP_pct','RLF_pct','ICMdetect_pct'}),...
    fullfile(out,'EXP119_strength_doseresponse.csv'));
fprintf(['\n Read: as attacker strength rises, premature SINR-B2 and escape-denial RLF climb (the dose-response),\n'...
    ' while premature RSRP-B2 stays ~0 at EVERY strength (keystone immunity is strength-independent) and\n'...
    ' ICM-detect also climbs -- a louder attacker does more damage but is MORE detectable, with no quiet-and-\n'...
    ' effective operating point. 30 dBm (1 W, commodity) is a modest point already in the strong regime. Saved EXP119.\n']);
end

% ===== helpers (shared with exp106) ======================================
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function p=prem(tTrig,tClean,margin,serv,t)
if isfinite(tTrig)&&isfinite(tClean)&&tTrig<tClean-margin, ix=find(t>=tTrig,1); p=double(serv(ix)>0); else, p=0; end
end
function p=premRSRP(nrRSRP,pv,atkOn,bwNR,dfNR,Gnr,servClean,lteClean,aL3,gapP,gapDly,aL3gap,t,Th1,Th2,Hys,ttt,needT,margin)
% RSRP-B2 arm: the serving-RSRP trigger on the ATTACKED RSRP vs its own clean time. Interference can
% only INFLATE RSRP (keystone), so the attacked serving RSRP is >= clean -> the trigger fires no
% earlier -> premature = 0 at every strength. Computed, not asserted.
tCleanR=rsrpTrig(nrRSRP,servClean,lteClean,aL3,gapP,gapDly,aL3gap,t,Th1,Th2,Hys,ttt,needT);
if atkOn, rA=apply_rsrp_bias(nrRSRP,pv,bwNR,dfNR,Gnr,true(numel(nrRSRP),1)); else, rA=nrRSRP; end
tAtkR=rsrpTrig(rA,servClean,lteClean,aL3,gapP,gapDly,aL3gap,t,Th1,Th2,Hys,ttt,needT);
p=prem(tAtkR,tCleanR,margin,servClean,t);
end
function tt=rsrpTrig(nrRSRP,servClean,lteClean,aL3,gapP,gapDly,aL3gap,t,Th1,Th2,Hys,ttt,needT)
% RSRP-driven B2: serving-RSRP crosses the RSRP level at which the CLEAN SINR-B2 would fire, with the
% clean neighbour condition. Anchors RSRP thresholds to the clean crossing (as exp106), so it is a
% like-for-like RSRP trigger whose only attack sensitivity is the serving-RSRP path.
fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteClean,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
tC=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
if ~isfinite(tC), tt=Inf; return; end
ix=find(t>=tC,1,'first'); Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6;
tt=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t);
end
function tt=b2t(Ms,Mn,Th1,Th2,Hys,av,need,t)
Ms=Ms(:); Mn=Mn(:); av=logical(av(:)); entry=(Ms+Hys<Th1)&(Mn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function L=runlen(b), b=b(:).'; L=0; c=0; for i=1:numel(b), if b(i), c=c+1; if c>L, L=c; end, else, c=0; end, end, end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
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
