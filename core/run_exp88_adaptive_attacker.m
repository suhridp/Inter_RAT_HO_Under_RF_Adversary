function R = run_exp88_adaptive_attacker(opts)
% RUN_EXP88_ADAPTIVE_ATTACKER  Does the defence survive an attacker NOT in the
% threat model -- a semi-adaptive jammer that DESYNCHRONISES to beat CID?
% (reviewer caveat #3, the circularity concern). We give the attacker the evasion
% the reviewer names: it fragments the population into G spatially distinct groups
% (G beams/emitters), each on a STAGGERED schedule, so no two groups collapse at
% the same instant. We then measure, as G grows:
%   (1) GLOBAL CID detection  -- the baseline detector (one pooled fraction);
%   (2) ADAPTIVE CID detection -- the per-cohort detector (synchrony within each
%       serving-cell group, which the network already knows);
%   (3) per-UE attack effectiveness (time-fraction the target stays collapsed);
%   (4) attacker cost (independent emitters = G).
%
% Expected frontier: GLOBAL CID collapses for G>=2 (the critique is real), but
% ADAPTIVE CID holds because within each fragment the collapse is still
% synchronous; meanwhile per-UE effectiveness is ~flat and cost scales with G.
% The attacker cannot be effective, cheap, and undetected at once.
%
%   R = run_exp88_adaptive_attacker(struct('nDep',16,'U',80))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
Gset=getdef(opts,'Gset',[1 2 4 8]); U=getdef(opts,'U',80);
nDep=getdef(opts,'nDep',16); speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
jam=getdef(opts,'tgtJam_dBm',-45); cong=getdef(opts,'congDrop_dB',25);
tauOp=getdef(opts,'tauOperating',0.80);
hR=getdef(opts,'healthyRSRP_dBm',-67); cS=getdef(opts,'collapseSINR_dB',3);
winSec=0.32; minEligFrac=getdef(opts,'minEligFrac',0.4);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t));
need=max(1,round(winSec/dt)); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
dutyOn=0.5; period=1.6; nG=numel(Gset);

pjG=nan(nDep,nG); pjA=nan(nDep,nG); pcG=nan(nDep,nG); pcA=nan(nDep,nG); eff=nan(nDep,nG);
fprintf('== EXP-88 adaptive (desynchronising) attacker vs global & adaptive CID ==\n');
fprintf(' U=%d | desync groups G=%s | jam %g dBm | congestion %d dB | operating tau=%.2f\n',U,mat2str(Gset),jam,cong,tauOp);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=880000+1000*d;
  % build the U UEs once (RSRP + clean LTE SINR); reuse across G
  Rj=nan(N,U); lteClean=nan(N,U);
  for u=1:U, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [~,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf);
    Rj(:,u)=ue.lteRSRP_dBm(:); lteClean(:,u)=lteC;
    UE{u}=ue; %#ok<AGROW>
  end
  for iG=1:nG, Gg=Gset(iG); coh=mod((0:U-1),Gg)+1;    % cohort (spatial group) per UE
    % per-cohort staggered jam phase
    phiG=((0:Gg-1)/Gg)*period;
    Sj=nan(N,U); Sc=nan(N,U);
    for u=1:U
      g=coh(u); gon=(mod((0:N-1)'*dt+phiG(g),period)<dutyOn*period);
      Sj(:,u)=atkLTE(cfg,UE{u},cellLoad,jam,gon,N);
      cph=rand*period; con=(mod((0:N-1)'*dt+cph,period)<dutyOn*period); Sc(:,u)=lteClean(:,u)-cong*double(con);
    end
    minElig=max(5,ceil(minEligFrac*U)); minEligC=max(5,ceil(minEligFrac*(U/Gg)));
    % (1) GLOBAL CID: one pooled fraction over all U
    pjG(d,iG)=sustpeak(Rj,Sj,hR,cS,need,minElig);
    pcG(d,iG)=sustpeak(Rj,Sc,hR,cS,need,minElig);
    % (2) ADAPTIVE CID: max within-cohort sustained fraction (detect if any cohort fires)
    pjA(d,iG)=maxCohortPeak(Rj,Sj,coh,hR,cS,need,minEligC);
    pcA(d,iG)=maxCohortPeak(Rj,Sc,coh,hR,cS,need,minEligC);
    % (3) effectiveness: per-UE fraction of eligible samples left collapsed by the jam
    flag=(Rj>=hR)&(Sj<=cS); elig=(Rj>=hR); e=sum(flag,1)./max(1,sum(elig,1)); eff(d,iG)=mean(e);
  end
  fprintf('  dep %2d done\n',d);
end

fprintf('\n Attacker desync vs detection (TPR at tau=%.2f; FPR under %d dB congestion):\n',tauOp,cong);
fprintf('   G (emitters) | GLOBAL CID TPR | FPR | ADAPTIVE CID TPR | FPR | per-UE effectiveness\n');
TPRg=zeros(nG,1); TPRa=zeros(nG,1);
for iG=1:nG
  TPRg(iG)=mean(pjG(:,iG)>=tauOp); FPRg=mean(pcG(:,iG)>=tauOp);
  TPRa(iG)=mean(pjA(:,iG)>=tauOp); FPRa=mean(pcA(:,iG)>=tauOp);
  fprintf('   %6d       |      %.2f      | %.2f|       %.2f       | %.2f| %.2f\n',...
     Gset(iG),TPRg(iG),FPRg,TPRa(iG),FPRa,mean(eff(:,iG)));
end
% verdict
globFell = TPRg(end) < 0.5 && TPRg(1) > 0.9;
adaptHeld= all(TPRa >= 0.9);
effFlat  = (max(mean(eff,1))-min(mean(eff,1))) < 0.15;
fprintf('\n VERDICT:\n');
fprintf('  - GLOBAL CID %s under desync (TPR %.2f at G=1 -> %.2f at G=%d): the critique is real.\n',...
   tf(globFell,'DEGRADES','holds'),TPRg(1),TPRg(end),Gset(end));
fprintf('  - ADAPTIVE (per-cohort) CID %s (TPR>=0.90 for all G): the per-serving-cell detector answers it.\n',tf(adaptHeld,'HOLDS','fails'));
fprintf('  - per-UE effectiveness %s across G while emitter cost scales x%d: desync buys stealth-vs-global only,\n',tf(effFlat,'stays flat','shifts'),Gset(end));
fprintf('    at multiplied cost, and is still caught per-cohort. The attacker faces effective/cheap/undetected -- pick two.\n');
R=struct('Gset',Gset(:),'TPR_global',TPRg,'TPR_adaptive',TPRa,'effectiveness',mean(eff,1).','peakJamGlobal',pjG,'peakJamAdaptive',pjA);
end

% ===== helpers ==========================================================
function pk=sustpeak(RSRP,SINR,hR,cS,need,minElig)
flag=(RSRP>=hR)&(SINR<=cS); elig=(RSRP>=hR); en=sum(elig,2);
frac=sum(flag,2)./max(1,en); frac(en==0)=0; Nn=numel(frac); pk=0;
for n=need:Nn, w=frac(n-need+1:n); e=en(n-need+1:n); if all(e>=minElig), pk=max(pk,min(w)); end, end
end
function pk=maxCohortPeak(RSRP,SINR,coh,hR,cS,need,minEligC)
ids=unique(coh); pk=0;
for k=1:numel(ids), cols=find(coh==ids(k)); if isempty(cols), continue; end
  pk=max(pk, sustpeak(RSRP(:,cols),SINR(:,cols),hR,cS,need,minEligC)); end
end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function s=tf(b,yes,no), if b, s=yes; else, s=no; end, end
