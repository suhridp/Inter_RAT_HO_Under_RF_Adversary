function R = run_exp117_static_vs_moving(opts)
% RUN_EXP117_STATIC_VS_MOVING  Static vs moving attacker, paired on identical UEs, on the
% CURRENT fidelity-correct engine (biased-RSRP-safe ICM flag, honest signaling). Answers two
% axes the mobile suite left open:
%   (1) ATTACK EFFECT: a moving (roaming) emitter sweeps a path and significantly hits MORE UEs
%       than a static emitter of equal EIRP parked at one point -> moving has more effect.
%   (2) LOCALIZATION: a static emitter imprints a STATIONARY compact flagged cluster -> localizable
%       to a tight RMSE by averaging the fixed centroid (and separable from diffuse congestion by
%       compactness); a moving emitter is caught BY its centroid MOTION (exp104) but localizes
%       looser per-epoch. Static = easy to find, low effect; moving = harder to pin, high effect.
%
% Matched design: each UE is built ONCE (clean / peak / congestion SINR + RSRP + track). The static
% and moving arms apply the SAME servClean/servPeak through apply_moving_jammer with only g(t)
% differing (static jammer at a fixed point vs roaming chord), so the two arms are perfectly paired.
% Nested-subset UE sweep {10..500} as in exp104 (build 500 once, evaluate on the first Nue).
%
%   R = run_exp117_static_vs_moving(struct('nDep',8))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261202),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1);
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;

nDep=getdef(opts,'nDep',8); Nmax=getdef(opts,'Nmax',500);
NueList=getdef(opts,'NueList',[10 50 100 200 300 500]);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',50); jamSpeed=getdef(opts,'jamSpeed_mps',15); jamH=getdef(opts,'jamHeight_m',1.5);
Pref=-50; flagDB=getdef(opts,'flagDB',8); rsrpFloor=getdef(opts,'rsrpFloor_dBm',-110);  % flag = sensitive ICM anomaly
hitDB=getdef(opts,'hitDB',15); tHold=getdef(opts,'tHold_s',0.5); congLoad=getdef(opts,'congLoad',0.9);  % hit = SEVERE degradation
minUEs=getdef(opts,'minUEs',3); spdLo=getdef(opts,'centroidSpeedLo_mps',3); spdHi=getdef(opts,'centroidSpeedHi_mps',2.5);
sprdMax=getdef(opts,'spreadMax_m',160);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s;
step=max(1,round(1.0/dt)); ti=1:step:N; T=numel(ti); tt=t(ti); hold_ep=max(1,round(tHold/(step*dt)));
nC=cfg.w2.numNRcells; C=cfg.w2.nrCellPos_m; ctr=mean(C,1); loadFloor=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;
congCells=C(:,1)>0; loadCong=loadFloor; loadCong(congCells)=congLoad;
% (static jammer position jpS is set PER DEPLOYMENT at the measured UE-density hotspot -- see pre-pass below)

nN=numel(NueList);
hitS=zeros(nN,nDep); hitM=zeros(nN,nDep);                                % UEs significantly hit (effect)
detS=zeros(nN,nDep); detM=zeros(nN,nDep); fpS=zeros(nN,nDep); fpM=zeros(nN,nDep);
rmS=nan(nN,nDep);     rmM=nan(nN,nDep);

fprintf('EXP-117 static vs moving | %d dep | Nue [%s] | EIRP %g dBm | static@outer-ring-edge, moving@%g m/s (flag>=%g dB, hit>=%g dB)\n',...
    nDep,num2str(NueList),eirp,jamSpeed,flagDB,hitDB);
for d=1:nDep, off=1170000+1000*d;
  jamM=w2_jammer_trajectory(cfg,off,struct('speed_mps',jamSpeed,'height_m',jamH)); jpM=jamM.position_m(ti,:);
  % --- pre-pass: place the STATIC jammer at the UE-density hotspot (best case for a static attacker) ---
  AX=zeros(Nmax*T,1); AY=zeros(Nmax*T,1);
  for u=1:Nmax, spp=speeds(mod(u-1,numel(speeds))+1);
    tr=w2_edge_roam_trajectory(cfg,off+u,struct('speed_mps',spp));
    AX((u-1)*T+(1:T))=tr.position_m(ti,1); AY((u-1)*T+(1:T))=tr.position_m(ti,2);
  end
  gsz=50; key=round(AX/gsz)+1i*round(AY/gsz); [uk,~,ic]=unique(key); cnts=accumarray(ic,1);
  [~,mi]=max(cnts); jpS=[real(uk(mi)) imag(uk(mi))]*gsz;                 % densest 50 m bin -> static jammer here
  flSa=false(Nmax,T); flMa=false(Nmax,T); flCo=false(Nmax,T); PX=zeros(Nmax,T); PY=zeros(Nmax,T);
  hS=false(Nmax,1); hM=false(Nmax,1);
  for u=1:Nmax, sp=speeds(mod(u-1,numel(speeds))+1); uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,~]=w2_all_sinr_relevel(cfg,ue,loadFloor,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); rsrp=ue.nrRSRP_dBm(:,sc);
    servPeak=atkNR(cfg,ue,loadFloor,Pref,true(N,1),sc);
    [nrCong,~,~]=w2_all_sinr_relevel(cfg,ue,loadCong,-Inf,-Inf,-Inf); servCong=nrCong(:,sc);
    % same clean/peak through both jammer geometries (perfectly paired)
    gS=10.^((jammer_rx_power(eirp,jpS,         ue.position_m,fcNR,jamH,ueH,hE)-Pref)/10);
    gM=10.^((jammer_rx_power(eirp,jamM.position_m,ue.position_m,fcNR,jamH,ueH,hE)-Pref)/10);
    servS=apply_moving_jammer(servClean,servPeak,gS);
    servM=apply_moving_jammer(servClean,servPeak,gM);
    dS=servClean(ti)-servS(ti); dM=servClean(ti)-servM(ti); dCg=servClean(ti)-servCong(ti);
    flSa(u,:)=((dS>=flagDB)&(rsrp(ti)>rsrpFloor)).'; flMa(u,:)=((dM>=flagDB)&(rsrp(ti)>rsrpFloor)).';
    flCo(u,:)=((dCg>=flagDB)&(rsrp(ti)>rsrpFloor)).'; PX(u,:)=ue.position_m(ti,1).'; PY(u,:)=ue.position_m(ti,2).';
    hS(u)=runlen(dS>=hitDB)>=hold_ep; hM(u)=runlen(dM>=hitDB)>=hold_ep;    % sustained significant hit
  end
  for k=1:nN, Nue=NueList(k); idx=1:Nue;
    hitS(k,d)=mean(hS(idx)); hitM(k,d)=mean(hM(idx));
    [ds,rs]=staticsrc(flSa(idx,:),PX(idx,:),PY(idx,:),jpS,minUEs,spdHi,sprdMax,tt);
    [dm,rm]=movesrc (flMa(idx,:),PX(idx,:),PY(idx,:),jpM,minUEs,spdLo,sprdMax,tt);
    [cs,~ ]=staticsrc(flCo(idx,:),PX(idx,:),PY(idx,:),jpS,minUEs,spdHi,sprdMax,tt);
    [cm,~ ]=movesrc (flCo(idx,:),PX(idx,:),PY(idx,:),jpM,minUEs,spdLo,sprdMax,tt);
    detS(k,d)=ds; detM(k,d)=dm; fpS(k,d)=cs; fpM(k,d)=cm;
    if ds&&isfinite(rs), rmS(k,d)=rs; end
    if dm&&isfinite(rm), rmM(k,d)=rm; end
  end
  fprintf('  dep %2d done\n',d);
end

fprintf('\n STATIC vs MOVING (EIRP %g dBm; detect TPR / congestion FPR / localization RMSE)\n',eirp);
fprintf('   %-7s | %5s | %-10s | %-8s | %-9s | %-12s\n','mode','Nue','hit %','TPR %','cong FPR %','RMSE (m)');
R.rows={};
for mode=["static" "moving"]
  for k=1:nN
    if mode=="static", h=mean(hitS(k,:)); tp=mean(detS(k,:)); fp=mean(fpS(k,:)); r=rmS(k,:);
    else,              h=mean(hitM(k,:)); tp=mean(detM(k,:)); fp=mean(fpM(k,:)); r=rmM(k,:); end
    r=r(isfinite(r)); rs=iff(isempty(r),NaN,median(r));
    fprintf('   %-7s | %5d | %8.1f   | %6.1f  | %7.1f   | %s\n',mode,NueList(k),100*h,100*tp,100*fp,...
        iff(isnan(rs),'    n/a',sprintf('%6.0f',rs)));
    R.rows(end+1,:)={char(mode),NueList(k),100*h,100*tp,100*fp,rs}; %#ok<AGROW>
  end
end
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(R.rows,'VariableNames',{'mode','Nue','hit_pct','TPR_pct','congFPR_pct','RMSE_m'}),...
    fullfile(out,'EXP117_static_vs_moving.csv'));
fprintf(['\n Read: the MOVING emitter should significantly hit a LARGER UE fraction than the equal-EIRP STATIC\n'...
    ' one (it sweeps a path instead of sitting on one footprint) -- moving has more effect. Localization\n'...
    ' inverts: the STATIC emitter is pinned to a TIGHT RMSE (its flagged centroid does not move -> average it),\n'...
    ' while the MOVING emitter localizes looser per-epoch. Both reject regional congestion (low FPR): static by\n'...
    ' COMPACTNESS (point source vs diffuse load), moving by MOTION. Saved EXP117.\n']);
end

% ===== helpers ===========================================================
function [detected,rmse]=staticsrc(flag,PX,PY,jp,minUEs,spdHi,sprdMax,tt)
% STATIONARY compact point-source detector: compact + persistent + centroid (near-)stationary.
% Localization = mean centroid over valid epochs vs the fixed jammer position.
T=size(flag,2); cx=nan(T,1); cy=nan(T,1); sp=nan(T,1);
for j=1:T, F=find(flag(:,j)); if numel(F)>=minUEs
    cx(j)=mean(PX(F,j)); cy(j)=mean(PY(F,j)); sp(j)=median(hypot(PX(F,j)-cx(j),PY(F,j)-cy(j)));
  end
end
val=find(~isnan(cx)); detected=0; rmse=NaN;
if numel(val)>=3
  dd=hypot(diff(cx(val)),diff(cy(val))); dtv=diff(tt(val)); v=dd./max(dtv,eps);
  stationary=median(v)<=spdHi; compact=median(sp(val))<=sprdMax; persist=numel(val)>=3;
  detected=double(stationary && compact && persist);
  mcx=mean(cx(val)); mcy=mean(cy(val)); rmse=hypot(mcx-jp(1),mcy-jp(2));   % fixed-centroid localization
end
end
function [detected,rmse]=movesrc(flag,PX,PY,jp,minUEs,spdLo,sprdMax,tt)
% moving compact point-source detector (as exp104): centroid MOVES at a jammer-plausible speed.
T=size(flag,2); cx=nan(T,1); cy=nan(T,1); sp=nan(T,1);
for j=1:T, F=find(flag(:,j)); if numel(F)>=minUEs
    cx(j)=mean(PX(F,j)); cy(j)=mean(PY(F,j)); sp(j)=median(hypot(PX(F,j)-cx(j),PY(F,j)-cy(j)));
  end
end
val=find(~isnan(cx)); detected=0; rmse=NaN;
if numel(val)>=2
  dd=hypot(diff(cx(val)),diff(cy(val))); dtv=diff(tt(val)); v=dd./max(dtv,eps);
  movesEnough=max(v)>=spdLo; compact=median(sp(val))<=sprdMax; persist=numel(val)>=3;
  detected=double(movesEnough && compact && persist);
  e=hypot(cx(val)-jp(val,1),cy(val)-jp(val,2)); rmse=mean(e);             % per-epoch chase
end
end
function L=runlen(b), b=b(:).'; L=0; c=0; for i=1:numel(b), if b(i), c=c+1; if c>L, L=c; end, else, c=0; end, end, end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function y=iff(c,a,b), if c, y=a; else, y=b; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
