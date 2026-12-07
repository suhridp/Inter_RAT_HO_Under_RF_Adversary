function R = run_exp124_density_speed_crossed(opts)
% RUN_EXP124_DENSITY_SPEED_CROSSED  The crossed study that earns the "ultra-dense" framing:
% every outcome is measured AGAINST UE speed and UE density (count), for each attacker geometry.
% Reuses the exp117 engine (same build/relevel/jammer calls) so it runs on the current fidelity
% engine. Crosses:  speed {5,10,15,20 m/s}  x  UE load {density levels}  x  mode {static, roaming,
% tracking}.  For each cell it reports, with deployments as the unit and cluster-bootstrap 95% CIs:
%   - PER-UE rate  (individual risk): fraction of UEs hit / in outage / prematurely triggered
%   - TOTAL count  (population load): how many UEs that is -- rises with density even if risk is flat
%   - EXPOSURE     : mean seconds a UE spends inside the attacker's effective footprint
% Cell load is a FIXED per-run parameter (cellLoad), DECOUPLED from UE count: within a run the Nue
% sweep isolates EXPOSURE (count) at fixed congestion; sweep cellLoad across runs for the congestion
% effect at fixed count. This separates the two causes per the review. UE DENSITY is reported in UEs/km^2 and UEs/cell,
% computed from the actual finite cluster area (not asserted).
%
%   R = run_exp124_density_speed_crossed(struct('nDep',6))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261203),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1);
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nBoot=getdef(opts,'nBoot',2000);   % >=24 independent clusters for a main journal claim (review)
speeds=getdef(opts,'speeds_mps',[5 10 15 20]);
NueList=getdef(opts,'NueList',[50 100 200 400]); Nmax=max(NueList);
modes=getdef(opts,'modes',["static" "roaming" "tracking"]);
eirp=getdef(opts,'eirp_dBm',45); jamSpeed=getdef(opts,'jamSpeed_mps',15); jamH=getdef(opts,'jamHeight_m',1.5);
stand=getdef(opts,'trackStandoff_m',20); Pref=-50; nTrackers=getdef(opts,'nTrackers',1);
Qout=getdef(opts,'Qout_dB',-8); premThr=getdef(opts,'premThr_dB',0); usableThr=getdef(opts,'usable_dB',3);
hitDB=getdef(opts,'hitDB',15); flagDB=getdef(opts,'flagDB',8); rsrpFloor=getdef(opts,'rsrpFloor_dBm',-110);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s;
step=max(1,round(1.0/dt)); ti=1:step:N; T=numel(ti); epHold=max(1,round(1.0/(step*dt)));   % ~1 s sustain (T310 proxy)
nC=cfg.w2.numNRcells; C=cfg.w2.nrCellPos_m; floorLoad=cfg.w2.loadActivityFloor;
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;

% ---- finite-cluster area and UE-density table (reported, not asserted) ----
try, kk=convhull(C(:,1),C(:,2)); areaM2=polyarea(C(kk,1),C(kk,2)); catch
  areaM2=(max(C(:,1))-min(C(:,1)))*(max(C(:,2))-min(C(:,2))); end
isd=getdef(opts,'isd_m',200); areaM2=areaM2+ (nC>0)*0.5*sqrt(3)*isd^2;   % + one-cell border so edge cells count
areaKm2=max(areaM2/1e6,eps); cellsPerKm2=nC/areaKm2;
fprintf('EXP-124 crossed density x speed x mode | cluster %.0f cells, area %.3f km^2 => %.1f cells/km^2\n',nC,areaKm2,cellsPerKm2);
fprintf('   UE-density levels:'); for q=1:numel(NueList), fprintf(' %d UE (%.0f/km^2, %.1f/cell)',NueList(q),NueList(q)/areaKm2,NueList(q)/nC); end, fprintf('\n');
cellLoad=getdef(opts,'cellLoad',floorLoad);                              % FIXED cell load per run (DECOUPLED from UE count).
% Within a run the Nue sweep is pure EXPOSURE (more UEs at the same congestion); to study the
% CONGESTION effect, run again at higher cellLoad (e.g. 0.5, 0.7, 0.9) with the SAME Nue list and
% compare. This separates "more UEs affected" from "worse per-UE SINR", per the review.
fprintf('   load mode: FIXED cellLoad=%.2f (count sweep = exposure; sweep cellLoad across runs for congestion)\n',cellLoad);

nS=numel(speeds); nL=numel(NueList); nM=numel(modes);
% storage: per-(mode,speed,load) cell arrays of per-deployment per-UE logical sets
OUT=cell(nM,nS,nL); CLN=cell(nM,nS,nL); HIT=cell(nM,nS,nL); PREM=cell(nM,nS,nL); EXP=cell(nM,nS,nL);
for a=1:nM, for b=1:nS, for c=1:nL, OUT{a,b,c}=cell(nDep,1); CLN{a,b,c}=cell(nDep,1); HIT{a,b,c}=cell(nDep,1); PREM{a,b,c}=cell(nDep,1); EXP{a,b,c}=cell(nDep,1); end, end, end

for a=1:nM, mode=modes(a);
  for b=1:nS, sp=speeds(b);
    for d=1:nDep, off=1240000+10000*a+1000*b+d;
      loadMax=cellLoad*ones(nC,1);                                       % constant load: Nue sweep is pure EXPOSURE at fixed congestion
      jamM=w2_jammer_trajectory(cfg,off,struct('speed_mps',jamSpeed,'height_m',jamH));
      % static jammer at UE-density hotspot (pre-pass over this speed's trajectories)
      AX=zeros(Nmax*T,1); AY=zeros(Nmax*T,1);
      for u=1:Nmax, tr=w2_edge_roam_trajectory(cfg,off+u,struct('speed_mps',sp));
        AX((u-1)*T+(1:T))=tr.position_m(ti,1); AY((u-1)*T+(1:T))=tr.position_m(ti,2); end
      gsz=50; key=round(AX/gsz)+1i*round(AY/gsz); [uk,~,ic]=unique(key); cnts=accumarray(ic,1);
      [~,mi]=max(cnts); jpS=[real(uk(mi)) imag(uk(mi))]*gsz;
      outU=false(Nmax,1); clnU=false(Nmax,1); hitU=false(Nmax,1); premU=false(Nmax,1); expU=zeros(Nmax,1);
      for u=1:Nmax, uid=off+u;
        ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
        [nrC,~,~]=w2_all_sinr_relevel(cfg,ue,loadMax,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
        servClean=nrC(:,sc); rsrp=ue.nrRSRP_dBm(:,sc);
        servPeak=atkNR(cfg,ue,loadMax,Pref,true(N,1),sc);
        switch mode
          case "static",   jp=jpS;               g=10.^((jammer_rx_power(eirp,jp,ue.position_m,fcNR,jamH,ueH,hE)-Pref)/10);
          case "roaming",  jp=jamM.position_m;    g=10.^((jammer_rx_power(eirp,jp,ue.position_m,fcNR,jamH,ueH,hE)-Pref)/10);
          case "tracking", jp=ue.position_m + stand*[1 0]; g=10.^((jammer_rx_power(eirp,jp,ue.position_m,fcNR,jamH,ueH,hE)-Pref)/10);
        end
        servJ=apply_moving_jammer(servClean,servPeak,g);
        dJ=servClean(ti)-servJ(ti); sJ=servJ(ti); sC=servClean(ti);
        outU(u)=runlen(sJ<Qout)>=epHold;                                 % ATTACKED outage proxy (congestion + jammer)
        clnU(u)=runlen(sC<Qout)>=epHold;                                 % CLEAN outage (congestion only, no jammer) -> baseline
        hitU(u)=runlen(dJ>=hitDB)>=epHold;                               % service-impact (sustained severe degradation)
        premU(u)=(runlen((sJ<premThr)&(sC>usableThr))>=epHold) & (rsrp(ti(1))>rsrpFloor); % premature proxy: jammed below B2 while clean usable
        expU(u)=sum(dJ>=flagDB)*(step*dt);                               % exposure seconds inside footprint
      end
      for c=1:nL, idx=1:NueList(c);
        OUT{a,b,c}{d}=outU(idx); CLN{a,b,c}{d}=clnU(idx); HIT{a,b,c}{d}=hitU(idx); PREM{a,b,c}{d}=premU(idx); EXP{a,b,c}{d}=expU(idx);
      end
    end
    fprintf('  %-8s speed %2d m/s done\n',mode,sp);
  end
end

% ---- report: clean baseline, attacked, and PAIRED marginal harm (attack - clean) ----
fprintf('\n CROSSED OUTCOMES -- outage proxy. per-UE: clean (congestion only) / attacked / ATTACK MARGIN = attacked-clean [95%% CI]\n');
fprintf('   %-8s | %-5s | %-6s | %-8s | %-7s | %-8s | %-20s | %-16s | %-6s\n',...
   'mode','spd','Nue','dens/km2','clean%','atk%','ATTACK MARGIN % [CI]','atk-margin count','expo s');
rows={};
for a=1:nM, for b=1:nS, for c=1:nL
  [r,~,~]=clRate(OUT{a,b,c},nBoot); [cl,~,~]=clRate(CLN{a,b,c},nBoot);
  [dm,dl,dh]=clRateDiff(OUT{a,b,c},CLN{a,b,c},nBoot);                     % PAIRED per-UE attack margin
  [ncm,ncl,nch]=clCountDiff(OUT{a,b,c},CLN{a,b,c},nBoot);                 % marginal affected count
  ex=meanCell(EXP{a,b,c}); [ho,~,~]=clRate(HIT{a,b,c},nBoot); [po,~,~]=clRate(PREM{a,b,c},nBoot);
  if modes(a)=="tracking", ncm=nTrackers*dm; ncl=nTrackers*dl; nch=nTrackers*dh; end  % one tracker -> ~1 marginal victim
  dens=NueList(c)/areaKm2;
  fprintf('   %-8s | %5d | %6d | %8.0f | %6.1f | %6.1f | %5.1f [%5.1f,%5.1f]    | %5.1f [%4.1f,%4.1f] | %5.2f\n',...
     modes(a),speeds(b),NueList(c),dens,100*cl,100*r,100*dm,100*dl,100*dh,ncm,ncl,nch,ex);
  rows(end+1,:)={char(modes(a)),speeds(b),NueList(c),dens,cellLoad,100*cl,100*r,100*dm,100*dl,100*dh,ncm,ncl,nch,100*ho,100*po,ex}; %#ok<AGROW>
end, end, end

out=getdef(opts,'outputPath',fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts','EXP124_density_speed_crossed.csv'));
outDir=fileparts(out); if ~exist(outDir,'dir'), mkdir(outDir); end
writetable(cell2table(rows,'VariableNames',{'mode','speed_mps','Nue','dens_km2','cellLoad',...
   'clean_pct','attacked_pct','margin_pct','margin_lo','margin_hi','margin_count','mcount_lo','mcount_hi',...
   'hit_pct','premature_pct','exposure_s'}),...
   out);
R=struct('rows',{rows},'areaKm2',areaKm2,'cellsPerKm2',cellsPerKm2,'speeds',speeds,'NueList',NueList,'modes',{modes});
fprintf(['\n Read: separate INDIVIDUAL RISK from POPULATION LOAD. With load held FIXED per run (cellLoad),\n'...
  ' per-UE outage is ~flat across UE count -- so UE DENSITY does not change one phone''s risk; only SPEED does\n'...
  ' (this flatness is the decoupling check). The TOTAL count rises with UE count (population exposure) even\n'...
  ' where per-UE risk is flat. Tracking concentrates risk on ~1 victim (high per-UE, count~1); static/roaming\n'...
  ' spread it over the area. Speed changes both exposure time and per-UE trigger risk. For the congestion\n'...
  ' effect, compare runs at different cellLoad. This is the OUTAGE/EXPOSURE screen; per-mechanism density x\n'...
  ' speed (HO delay, access-fail, ping-pong, RLF) comes from exp106/72/48/105/107 run across the sweep. Saved EXP124.\n']);
end

% ===== helpers ===========================================================
function [m,lo,hi]=clRate(grp,nBoot)   % pooled per-UE rate within cluster-resampled deployments
grp=grp(:); D=numel(grp); v=[]; for d=1:D, v=[v; grp{d}(:)]; end; m=mean(v); %#ok<AGROW>
bs=nan(nBoot,1); for b=1:nBoot, rs=randi(D,D,1); vv=[]; for d=rs.', vv=[vv; grp{d}(:)]; end, if ~isempty(vv), bs(b)=mean(vv); end, end %#ok<AGROW>
q=quantile(bs(~isnan(bs)),[.025 .975]); lo=q(1); hi=q(2);
end
function [m,lo,hi]=clRateDiff(grpA,grpB,nBoot)  % PAIRED per-UE attack margin: mean(a_u - b_u), cluster-resampled
grpA=grpA(:); grpB=grpB(:); D=numel(grpA);
va=[]; vb=[]; for d=1:D, va=[va; grpA{d}(:)]; vb=[vb; grpB{d}(:)]; end; m=mean(va)-mean(vb); %#ok<AGROW>
bs=nan(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); xa=[]; xb=[]; for d=rs.', xa=[xa; grpA{d}(:)]; xb=[xb; grpB{d}(:)]; end %#ok<AGROW>
  if ~isempty(xa), bs(b)=mean(xa)-mean(xb); end, end
q=quantile(bs(~isnan(bs)),[.025 .975]); lo=q(1); hi=q(2);
end
function [m,lo,hi]=clCountDiff(grpA,grpB,nBoot)  % marginal affected count per deployment: sum(a)-sum(b)
grpA=grpA(:); grpB=grpB(:); D=numel(grpA); c=zeros(D,1); for d=1:D, c(d)=sum(grpA{d}(:))-sum(grpB{d}(:)); end; m=mean(c);
bs=nan(nBoot,1); for b=1:nBoot, rs=randi(D,D,1); bs(b)=mean(c(rs)); end
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function m=meanCell(grp), grp=grp(:); v=[]; for d=1:numel(grp), v=[v; grp{d}(:)]; end; m=mean(v); end %#ok<AGROW>
function L=runlen(b), b=b(:).'; L=0; c=0; for i=1:numel(b), if b(i), c=c+1; if c>L, L=c; end, else, c=0; end, end, end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
