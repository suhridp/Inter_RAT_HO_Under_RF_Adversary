function R = run_exp104_detection_localization(opts)
% RUN_EXP104_DETECTION_LOCALIZATION  The detect pillar, and where the {10..500} UE sweep
% does its real work: a single mobile emitter imprints a coherent RSRP-fine/SINR-collapsed
% signature that MOVES across the UEs it passes. Detect it, reject the confounders, and
% localize the moving source -- all as a function of concurrent UE count.
% ------------------------------------------------------------------------
% ICM flag (per UE, per time): nrRSRP healthy  AND  serving SINR collapsed. This is the
% targeted-interference signature (a blind jammer can only collapse SINR, never RSRP -- §7).
% Confounders that must NOT be called an attack:
%   congestion   : neighbour load spikes in a REGION -> SINR drops, RSRP fine -> ICM fires,
%                  but the flagged UEs are CELL-STATIC (centroid does not move). Hard case.
%   coverage hole: RSRP drops too -> ICM does NOT fire (correct negative, not modelled here).
% Moving-source detector: at each epoch take the flagged-UE centroid and spread; declare
% ATTACK only if the centroid MOVES at a jammer-plausible speed with COMPACT spread (point
% source). Congestion's centroid is static -> rejected. Localization = flagged-UE centroid
% vs the true jammer position.
%
% Sweeps concurrent UEs Nue in {10..500}: more UEs in the footprint per epoch -> sharper
% centroid -> higher TPR, lower localization RMSE. 500 UEs are built once per deployment and
% the detector is evaluated on the first Nue (nested subsets) so the sweep is cheap.
%
%   R = run_exp104_detection_localization(struct('nDep',8))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261127),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1);
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;

nDep=getdef(opts,'nDep',8); Nmax=getdef(opts,'Nmax',500);
NueList=getdef(opts,'NueList',[10 50 100 200 300 500]);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',50); jamSpeed=getdef(opts,'jamSpeed_mps',15); jamH=getdef(opts,'jamHeight_m',1.5);
Pref=-50; dropDB=getdef(opts,'dropDB',15); rsrpFloor=getdef(opts,'rsrpFloor_dBm',-110);
congLoad=getdef(opts,'congLoad',0.9); minUEs=getdef(opts,'minUEs',3);
spdLo=getdef(opts,'centroidSpeedLo_mps',3); sprdMax=getdef(opts,'spreadMax_m',160);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s;
step=max(1,round(1.0/dt)); ti=1:step:N; T=numel(ti); tt=t(ti);                 % 1 s detector cadence
nC=cfg.w2.numNRcells; C=cfg.w2.nrCellPos_m; loadFloor=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;
congCells=C(:,1)>0; loadCong=loadFloor; loadCong(congCells)=congLoad;          % regional congestion (x>0)

nN=numel(NueList);
TPR=zeros(nN,1); FPR=zeros(nN,1); RMSE=cell(nN,1); for k=1:nN, RMSE{k}=[]; end
detA=zeros(nN,nDep); detC=zeros(nN,nDep); rmseA=nan(nN,nDep);

fprintf('EXP-104 detection/localization | %d dep | Nue [%s] | jammer %g dBm @ %g m/s | ICM drop>=%g dB, RSRP>%g\n',...
    nDep,num2str(NueList),eirp,jamSpeed,dropDB,rsrpFloor);
flagDiag=zeros(nDep,1);
for d=1:nDep, off=1040000+1000*d;
  jam=w2_jammer_trajectory(cfg,off,struct('speed_mps',jamSpeed,'height_m',jamH)); jp=jam.position_m(ti,:);
  flagA=false(Nmax,T); flagC=false(Nmax,T); PX=zeros(Nmax,T); PY=zeros(Nmax,T);
  for u=1:Nmax, sp=speeds(mod(u-1,numel(speeds))+1); uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,~]=w2_all_sinr_relevel(cfg,ue,loadFloor,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); rsrp=ue.nrRSRP_dBm(:,sc);
    prxNR=jammer_rx_power(eirp,jam.position_m,ue.position_m,fcNR,jamH,ueH,hE);
    servPeak=atkNR(cfg,ue,loadFloor,Pref,true(N,1),sc); gNR=10.^((prxNR-Pref)/10);
    servMove=apply_moving_jammer(servClean,servPeak,gNR);
    [nrCong,~,~]=w2_all_sinr_relevel(cfg,ue,loadCong,-Inf,-Inf,-Inf); servCong=nrCong(:,sc);
    % ICM flag = jam/load-INDUCED SINR drop (vs clean counterfactual) with healthy RSRP. The drop
    % concentrates flags NEAR the interference source -> compact cluster (moving for a jammer,
    % regional-static for congestion). Deployable form uses each UE's own recent-SINR baseline.
    fa=((servClean(ti)-servMove(ti))>=dropDB)&(rsrp(ti)>rsrpFloor);
    fc=((servClean(ti)-servCong(ti))>=dropDB)&(rsrp(ti)>rsrpFloor);
    flagA(u,:)=fa(:).'; flagC(u,:)=fc(:).'; PX(u,:)=ue.position_m(ti,1).'; PY(u,:)=ue.position_m(ti,2).';
  end
  for k=1:nN, Nue=NueList(k); idx=1:Nue;
    [da,rm]=movesrc(flagA(idx,:),PX(idx,:),PY(idx,:),jp,minUEs,spdLo,sprdMax,tt);
    [dc,~ ]=movesrc(flagC(idx,:),PX(idx,:),PY(idx,:),jp,minUEs,spdLo,sprdMax,tt);
    detA(k,d)=da; detC(k,d)=dc; if da && isfinite(rm), rmseA(k,d)=rm; end
  end
  flagDiag(d)=mean(sum(flagA,1));                                      % mean attack-flagged UEs per epoch (Nmax)
  fprintf('  dep %2d done | mean attack-flagged UEs/epoch (%d UEs): %.1f\n',d,Nmax,flagDiag(d));
end

for k=1:nN
  TPR(k)=mean(detA(k,:)); FPR(k)=mean(detC(k,:)); r=rmseA(k,:); RMSE{k}=r(isfinite(r));
end
fprintf('\n DETECTION vs CONCURRENT UE COUNT (jammer %g dBm @ %g m/s)\n',eirp,jamSpeed);
fprintf('   %6s | %6s | %6s | %s\n','Nue','TPR','FPR','localization RMSE (m)');
for k=1:nN
  r=RMSE{k}; if isempty(r), rs='   n/a'; else, rs=sprintf('%5.0f (median)',median(r)); end
  fprintf('   %6d | %5.0f%% | %5.0f%% | %s\n',NueList(k),100*TPR(k),100*FPR(k),rs);
end

rows={}; for k=1:nN, r=RMSE{k}; rows(end+1,:)={NueList(k),100*TPR(k),100*FPR(k),iff(isempty(r),NaN,median(r))}; end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'Nue','TPR_pct','FPR_pct','RMSE_m'}),fullfile(out,'EXP104_detection.csv'));
R=struct('rows',{rows},'nDep',nDep);
fprintf(['\n Read: the moving-source detector should drive TPR -> 100%% and localization RMSE down as concurrent\n'...
    ' UEs rise (more flagged UEs per epoch -> sharper centroid), while FPR stays low (regional congestion is\n'...
    ' cell-static: its flagged-UE centroid does not move, so it is rejected). This is why the attack''s unbounded\n'...
    ' power is a liability -- a wider footprint flags more UEs and localizes the emitter faster. Saved EXP104.\n']);
end

% ===== helpers ===========================================================
function [detected,rmse]=movesrc(flag,PX,PY,jp,minUEs,spdLo,sprdMax,tt)
% moving compact point-source detector over flagged UEs; returns detection + localization RMSE
T=size(flag,2); cx=nan(T,1); cy=nan(T,1); sp=nan(T,1);
for j=1:T, F=find(flag(:,j)); if numel(F)>=minUEs
    cx(j)=mean(PX(F,j)); cy(j)=mean(PY(F,j)); sp(j)=median(hypot(PX(F,j)-cx(j),PY(F,j)-cy(j)));
  end
end
val=find(~isnan(cx));
detected=0; rmse=NaN;
if numel(val)>=2
  dd=hypot(diff(cx(val)),diff(cy(val))); dtv=diff(tt(val)); v=dd./max(dtv,eps);  % centroid speed between valid epochs
  movesEnough=max(v)>=spdLo; compact=median(sp(val))<=sprdMax; persist=numel(val)>=3;
  detected=double(movesEnough && compact && persist);
  e=hypot(cx(val)-jp(val,1),cy(val)-jp(val,2)); rmse=mean(e);
end
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function y=iff(c,a,b), if c, y=a; else, y=b; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
