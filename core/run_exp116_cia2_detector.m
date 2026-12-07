function R = run_exp116_cia2_detector(opts)
% RUN_EXP116_CIA2_DETECTOR  CIA^2 -- Cooperative Interference-Attack Attribution: a LEARNED detector
% over the multi-UE RSRP/SINR-inconsistency field, with a keystone detectability floor and an
% adaptive-evasion evaluation on held-out seeds. The single ML contribution (detection only).
% ------------------------------------------------------------------------
% Per deployment we build the panel of UEs (position, RSRP, clean & observed SINR) under one of five
% scenarios and extract spatiotemporal features of the inconsistency field (SINR collapsed below the
% clean baseline WHILE RSRP stays healthy -- the keystone signature):
%   clean / congestion / coverage-hole  -> label BENIGN (0)
%   attack-roaming / attack-tracking     -> label ATTACK (1)
% Features (7): max flagged-UE fraction; flagged-centroid speed (moving source); median spatial
% spread (compactness); RSRP-health fraction among SINR-dropped UEs (attack & congestion high,
% coverage-hole LOW -- the keystone discriminator); residual depth; temporal persistence; spatial
% coherence. A hand-rolled L2 logistic regression (no toolboxes) is trained on a TRAIN seed block and
% evaluated on a disjoint HELD-OUT seed block (TPR/FPR/accuracy/AUC). Then two adversarial checks:
%   (i) EVASION -- an attacker that lowers EIRP/duty to look benign; TPR vs attack EFFICACY shows the
%       DETECTABILITY FLOOR (to deny service it must collapse SINR with RSRP intact -> detectable);
%  (ii) congestion is the hard confounder (RSRP-healthy too) -> FPR must stay low via MOTION/health.
%
%   R = run_exp116_cia2_detector(struct('nTrain',120,'nTest',80,'nUE',50))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nTrain=getdef(opts,'nTrain',60); nTest=getdef(opts,'nTest',40); nUE=getdef(opts,'nUE',24);
nEvD=getdef(opts,'nEvasionDep',20);
nSeedRuns=getdef(opts,'nSeedRuns',1);      % >1 => report held-out metrics as mean+CI over independent seed blocks
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
jamH=getdef(opts,'jamHeight_m',1.5); dropThr=getdef(opts,'dropThr_dB',12); rsrpFloor=getdef(opts,'rsrpFloor_dBm',-110);
holeLoss=getdef(opts,'holeLoss_dB',20); congLoad=getdef(opts,'congLoad',0.9);
aL3=0.1294; Pref=-50; Gnr=10*log10(127); bwNR=7.2e6; dfNR=30e3;
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; step=max(1,round(1.0/dt)); ti=1:step:N; T=numel(ti); tt=t(ti);
nC=cfg.w2.numNRcells; C=cfg.w2.nrCellPos_m; loadFloor=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;
% ---- HARDENING (so the learned detector earns its score, not a trivial separation) ----
obsFrac=getdef(opts,'obsFrac',0.6);        % detector sees only a random subset of UEs (partial observability)
featNoise=getdef(opts,'featNoise',0.18);   % Gaussian measurement noise on standardized features
labelNoise=getdef(opts,'labelNoise',0.08); % fraction of TRAIN labels flipped (imperfect ground truth)
weakFrac=getdef(opts,'weakFrac',0.35);     % fraction of TRAIN attacks that are weak/near-threshold (hard positives)
eirpFull=getdef(opts,'eirpFull_dBm',50);   % full-strength attacker EIRP

% ---- generate labelled deployments (TRAIN seeds 1..nTrain, TEST seeds 10001..) ----
fprintf('EXP-116 CIA^2 learned detector | train %d / test %d deployments x %d UEs | held-out seeds\n',nTrain,nTest,nUE);
fprintf('  building TRAIN set (seeds 1..%d) [partial obs %.0f%%, label noise %.0f%%, %.0f%% weak positives]...\n',...
    nTrain,100*obsFrac,100*labelNoise,100*weakFrac);
% ---- train/eval over nSeedRuns INDEPENDENT seed blocks (CIs), fair non-ML baselines each run ----
MET=zeros(nSeedRuns,6);                    % [TPR FPR acc AUC ldaAcc singleAcc]
w1=[]; mu1=[]; sg1=[];
for run=1:nSeedRuns, soff=(run-1)*100000;
  if nSeedRuns>1, fprintf('  seed-run %d/%d (offset %d)...\n',run,nSeedRuns,soff); end
  [Xtr,ytr]=gen_set(1+soff,nTrain,true);
  [Xte,yte]=gen_set(10001+soff,nTest,false);
  mu=mean(Xtr,1); sg=std(Xtr,0,1); sg(sg==0)=1;
  Ztr=addnoise((Xtr-mu)./sg,featNoise,101+soff); Zte=addnoise((Xte-mu)./sg,featNoise,202+soff);
  w=logreg_fit(Ztr,ytr,1e-2,3000,0.5);
  pte=logreg_pred([ones(size(Zte,1),1) Zte],w); [tpr,fpr,acc]=rates(pte,yte,0.5); auc=aucroc(pte,yte);
  vtr=Ztr(:,4); cand=quantile(vtr,0.05:0.05:0.95); bestAcc=-1; bestThr=median(vtr);
  for c=cand, ac=mean(double(vtr>=c)==ytr); if ac>bestAcc, bestAcc=ac; bestThr=c; end, end
  stTe=double(Zte(:,4)>=bestThr); [~,~,accS]=rates(stTe,yte,0.5);
  m1=mean(Ztr(ytr==1,:),1); m0=mean(Ztr(ytr==0,:),1);
  Sw=cov(Ztr(ytr==1,:))+cov(Ztr(ytr==0,:))+1e-6*eye(size(Ztr,2)); wlda=pinv(Sw)*(m1-m0).';
  sl_tr=Ztr*wlda; thrL=0.5*(mean(sl_tr(ytr==1))+mean(sl_tr(ytr==0)));
  ldaTe=double((Zte*wlda)>=thrL); [tprL,fprL,accL]=rates(ldaTe,yte,0.5); %#ok<ASGLU>
  MET(run,:)=[tpr fpr acc auc accL accS];
  if run==1, w1=w; mu1=mu; sg1=sg;
    fprintf('\n HELD-OUT detection (run 1):  TPR %.1f%%  FPR %.1f%%  accuracy %.1f%%  AUC %.3f  (FPR is on the LOCALIZED congestion hotspot)\n',100*tpr,100*fpr,100*acc,auc);
    fprintf(' NON-ML baselines (fair): single-threshold acc %.1f%% | Fisher LDA acc %.1f%% -> CIA^2 over LDA %+.1f pp, over single-threshold %+.1f pp\n',...
        100*accS,100*accL,100*(acc-accL),100*(acc-accS));
    fprintf('   (LDA ~ logistic => a linear detector on keystone features suffices; heavy ML not required)\n');
  end
end
w=w1; mu=mu1; sg=sg1;                       % detectability floor uses run-1 model
if nSeedRuns>1
  qq=@(v)[mean(v) quantile(v,0.025) quantile(v,0.975)];
  tp=qq(MET(:,1)); fp=qq(MET(:,2)); a=qq(MET(:,3)); au=qq(MET(:,4)); gl=qq(MET(:,3)-MET(:,5));
  fprintf('\n HELD-OUT over %d independent seed blocks (mean [2.5%%,97.5%%]):\n',nSeedRuns);
  fprintf('   TPR %.1f [%.1f,%.1f] | FPR %.1f [%.1f,%.1f] | acc %.1f [%.1f,%.1f] | AUC %.3f [%.3f,%.3f]\n',...
      100*tp(1),100*tp(2),100*tp(3),100*fp(1),100*fp(2),100*fp(3),100*a(1),100*a(2),100*a(3),au(1),au(2),au(3));
  fprintf('   CIA^2 over LDA: %+.1f [%+.1f,%+.1f] pp accuracy  (if the CI straddles 0, the ML premium is not significant)\n',100*gl(1),100*gl(2),100*gl(3));
end
acc=MET(1,3); auc=MET(1,4); tpr=MET(1,1); fpr=MET(1,2);
R.baseline=struct('lda',MET(1,5),'single',MET(1,6)); R.metrics=MET;

% ---- evasion / detectability floor: attacker EIRP swept over a WIDE range ----
eirpList=getdef(opts,'evasion_eirp_dBm',[50 40 30 20 10 0 -10]);        % absolute EIRP (loud -> quiet)
fprintf('\n DETECTABILITY FLOOR (evasion): attacker lowers EIRP to look benign\n');
fprintf('   %-12s | %-16s | %-16s\n','EIRP (dBm)','attack outage %','detector TPR %');
R.evasion=[];
for eirp=eirpList
  fprintf('   EIRP %+5.0f dBm: building %d attack deployments...\n',eirp,nEvD);
  [Xe,~,rlfE]=gen_attack_eirp(20001+round(10*eirp),nEvD,eirp);
  Ze=addnoise((Xe-mu)./sg,featNoise,300+round(eirp)); pe=logreg_pred([ones(size(Ze,1),1) Ze],w);
  tpre=mean(pe>=0.5);
  fprintf('   %+7.0f      | %7.1f          | %7.1f\n',eirp,100*rlfE,100*tpre);
  R.evasion(end+1,:)=[eirp rlfE tpre]; %#ok<AGROW>
end
R.heldout=[tpr fpr acc auc]; R.w=w; R.mu=mu; R.sg=sg;
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writematrix([R.heldout; nan(1,4)],fullfile(out,'EXP116_cia2_heldout.csv'));
writematrix(R.evasion,fullfile(out,'EXP116_cia2_evasion.csv'));

% ---- ROC/PR across power: CIA^2 vs Fisher-LDA baseline, with 95% deployment-bootstrap CIs ----
% (requirement: held-out separability vs attack strength, uncertainty shown, linear baseline alongside)
rocEirp=getdef(opts,'roc_eirp_dBm',[50 40 30 20 10]); nRD=getdef(opts,'nRocDep',nEvD);
curveAt=getdef(opts,'roc_curve_eirp_dBm',30); nB=getdef(opts,'nRocBoot',2000);
fprintf('\n ROC/PR ACROSS POWER (held-out), CIA^2 vs Fisher-LDA, 95%% deployment-bootstrap CIs | balanced (%d+%d)/power\n',nRD,nRD);
fprintf('   %-10s | %-26s | %-26s\n','EIRP(dBm)','CIA^2  AUC[lo,hi] / AP','LDA  AUC[lo,hi] / AP');
R.rocpr=[];
for eirp=rocEirp
  [Xb,~]=gen_benign(40001+round(10*eirp),nRD);
  [Xa,~,~]=gen_attack_eirp(41001+round(10*eirp),nRD,eirp);
  Zc=addnoise(([Xb;Xa]-mu)./sg,featNoise,500+round(eirp)); yv=[zeros(nRD,1);ones(nRD,1)];
  pC=logreg_pred([ones(2*nRD,1) Zc],w); sL=Zc*wlda;
  aC=aucroc(pC,yv); apC=avgprec(pC,yv); aL=aucroc(sL,yv); apL=avgprec(sL,yv);
  [aCl,aCh]=boot2(pC,yv,@aucroc,nRD,nB); [aLl,aLh]=boot2(sL,yv,@aucroc,nRD,nB);
  fprintf('   %+8.0f  | %.3f [%.2f,%.2f] / %.3f | %.3f [%.2f,%.2f] / %.3f\n',eirp,aC,aCl,aCh,apC,aL,aLl,aLh,apL);
  R.rocpr(end+1,:)=[eirp aC aCl aCh apC aL aLl aLh apL]; %#ok<AGROW>
  if eirp==curveAt
    [fprC,tprC]=roccurve(pC,yv); [recC,preC]=prcurve(pC,yv);
    [fprL,tprL]=roccurve(sL,yv); [recL,preL]=prcurve(sL,yv);
  end
end
writematrix(R.rocpr,fullfile(out,'EXP116_rocpr_vs_power.csv'));
if exist('fprC','var')
  n=max([numel(fprC) numel(fprL)]); pad=@(v)[v; nan(n-numel(v),1)];
  writematrix([pad(fprC) pad(tprC) pad(fprL) pad(tprL)],fullfile(out,'EXP116_roc_curve.csv'));
  writematrix([pad(recC) pad(preC) pad(recL) pad(preL)],fullfile(out,'EXP116_pr_curve.csv'));
  fprintf('   ROC/PR curves at %+d dBm saved (EXP116_roc_curve.csv, EXP116_pr_curve.csv)\n',curveAt);
end
fprintf(['\n Read: under HARDENED conditions (partial observability, feature noise, label noise, weak positives)\n'...
    ' the learned detector now earns its score -- it should land high (~90s) but NOT trivially perfect, with FPR\n'...
    ' low (congestion rejected by motion/health; coverage hole never flags because RSRP drops too). The evasion\n'...
    ' table is the detectability FLOOR over absolute EIRP: as the attacker turns down to evade, BOTH its outage\n'...
    ' and the detector TPR fall toward zero together -- there is no quiet-but-effective operating point, because\n'...
    ' denying service requires an RSRP-healthy SINR collapse (keystone). Saved EXP116.\n']);

% ===== nested generators (share cfg etc.) ================================
  function [X,y]=gen_set(seed0,nD,isTrain)
    X=zeros(nD,7); y=zeros(nD,1);
    for d=1:nD, sidx=mod(d-1,4)+1; sc_seed=seed0+d;                      % cycle: clean/congestion/hole/roaming
      rsd=RandStream('twister','Seed',sc_seed+77);                       % independent stream for hardening draws
      eirpAtk=eirpFull;
      if isTrain && sidx==4 && rand(rsd)<weakFrac, eirpAtk=eirpFull-(6+12*rand(rsd)); end  % hard near-threshold positive
      [flag,PX,PY,dropHealth]=panel(sc_seed,sidx,eirpAtk);
      kObs=max(3,round(obsFrac*nUE)); obs=randperm(rsd,nUE,kObs);        % partial observability
      X(d,:)=feats(flag(obs,:),PX(obs,:),PY(obs,:),dropHealth); y(d)=double(sidx==4);
      if mod(d,8)==0, fprintf('      %d/%d deployments\n',d,nD); end
    end
    if isTrain && labelNoise>0                                           % imperfect training labels: flip a fraction
      rsf=RandStream('twister','Seed',seed0+12345); nf=round(labelNoise*nD);
      if nf>0, fi=randperm(rsf,nD,nf); y(fi)=1-y(fi); end
    end
  end
  function [X,y,rlf]=gen_attack_eirp(seed0,nD,eirpAtk)
    X=zeros(nD,7); y=ones(nD,1); rlfs=zeros(nD,1);
    for d=1:nD, sidx=4;                                                  % roaming (area) attack only
      rsd=RandStream('twister','Seed',seed0+d+77);
      [flag,PX,PY,dropHealth,rr]=panel(seed0+d,sidx,eirpAtk);
      kObs=max(3,round(obsFrac*nUE)); obs=randperm(rsd,nUE,kObs);
      X(d,:)=feats(flag(obs,:),PX(obs,:),PY(obs,:),dropHealth); rlfs(d)=rr;
    end
    rlf=mean(rlfs);
  end
  function [X,y]=gen_benign(seed0,nD)                                      % NEGATIVES only: clean/congestion/hole (sidx 1..3)
    X=zeros(nD,7); y=zeros(nD,1);
    for d=1:nD, sidx=mod(d-1,3)+1; rsd=RandStream('twister','Seed',seed0+d+77);
      [flag,PX,PY,dropHealth]=panel(seed0+d,sidx,eirpFull);
      kObs=max(3,round(obsFrac*nUE)); obs=randperm(rsd,nUE,kObs);
      X(d,:)=feats(flag(obs,:),PX(obs,:),PY(obs,:),dropHealth);
    end
  end
  function [flag,PX,PY,dropHealth,rlf]=panel(seed,sidx,eirpAtk)
    rng(seed,'twister'); sp=speeds(mod(seed,numel(speeds))+1); rlf=0;
    flag=false(nUE,T); PX=zeros(nUE,T); PY=zeros(nUE,T); dHnum=0; dHden=0;
    jam=w2_jammer_trajectory(cfg,seed,struct('speed_mps',15,'height_m',jamH));
    ringv=cfg.w2.nrCellRing; outer=find(ringv==max(ringv));              % localized-congestion hotspot (outer ring, where UEs are)
    hot=C(outer(1+mod(seed,numel(outer))),:); hotR=1.0*cfg.w2.isd_m;     % compact + STATIONARY -> only MOTION separates it from attack
    for u=1:nUE, uid=seed*1000+u;
      ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [nrC,~,~]=w2_all_sinr_relevel(cfg,ue,loadFloor,-Inf,-Inf,-Inf); [~,s0]=max(nrC(1,:));
      servClean=nrC(:,s0); rsrp=ue.nrRSRP_dBm(:,s0); servO=servClean; rsrpO=rsrp;
      switch sidx
        case 1 % clean
        case 2 % congestion: LOCALIZED compact STATIONARY hotspot, RSRP fine -- the HARD confounder. A diffuse
               % half-cluster load would be rejected trivially by compactness; a compact static hotspot can be
               % rejected ONLY by MOTION (its flagged centroid does not move), so this is the real leakage test.
          nearHot=hypot(C(:,1)-hot(1),C(:,2)-hot(2))<=hotR; loadC=loadFloor; loadC(nearHot)=congLoad;
          [nrCo,~,~]=w2_all_sinr_relevel(cfg,ue,loadC,-Inf,-Inf,-Inf); servO=nrCo(:,s0);
        case 3 % coverage hole (RSRP AND SINR drop in a region)
          inHole=ue.position_m(:,1)>0; servO=servClean-holeLoss*inHole; rsrpO=rsrp-holeLoss*inHole;
        case 4 % attack roaming (mobile jammer at absolute EIRP eirpAtk). (Single-victim tracking is NOT a
               % multi-UE signature -- it is caught by the victim's own certificate, exp109 -- so it
               % is out of CIA^2's area-detector scope by design.)
          prx=jammer_rx_power(eirpAtk,jam.position_m,ue.position_m,fcNR,jamH,ueH,hE);
          sp0=atkNR(cfg,ue,loadFloor,Pref,true(N,1),s0); g=10.^((prx-Pref)/10); servO=apply_moving_jammer(servClean,sp0,g);
          rsrpO=apply_rsrp_bias(rsrp,median(prx),bwNR,dfNR,Gnr,true(N,1));
      end
      dropMask = (servClean - servO) >= dropThr;
      fl = dropMask & (rsrpO > rsrpFloor);
      flag(u,:)=fl(ti).'; PX(u,:)=ue.position_m(ti,1).'; PY(u,:)=ue.position_m(ti,2).';
      dHnum=dHnum+sum(dropMask(ti) & (rsrpO(ti)>rsrpFloor)); dHden=dHden+sum(dropMask(ti));
      if sidx==4, rlf=rlf+double(sum(servO(ti)<-8)>=2); end             % sustained outage (>=2 epochs below Qout)
    end
    dropHealth = dHnum/max(dHden,1);                                     % fraction of SINR-dropped UEs that are RSRP-healthy
    if sidx==4, rlf=rlf/nUE; end
  end
end

% ===== feature + ML helpers =============================================
function f=feats(flag,PX,PY,dropHealth)
T=size(flag,2); cx=nan(T,1); cy=nan(T,1); sprd=nan(T,1); frac=zeros(T,1);
for j=1:T, F=find(flag(:,j)); frac(j)=numel(F)/size(flag,1);
  if numel(F)>=2, cx(j)=mean(PX(F,j)); cy(j)=mean(PY(F,j)); sprd(j)=median(hypot(PX(F,j)-cx(j),PY(F,j)-cy(j))); end
end
val=find(~isnan(cx)); csp=0;
if numel(val)>=2, dd=hypot(diff(cx(val)),diff(cy(val))); csp=max(dd); end
medsp=median(sprd(~isnan(sprd))); if isempty(medsp)||isnan(medsp), medsp=500; end
pers=mean(flag(:));                                                     % temporal persistence (mean flag density)
depth=sum(flag(:))/max(sum(flag(:)>0),1);                               % crude residual proxy
coh=1/(1+medsp/100);                                                    % compactness
f=[max(frac) csp medsp dropHealth depth pers coh];
end
function w=logreg_fit(Z,y,lam,iters,lr)
[n,d]=size(Z); X=[ones(n,1) Z]; w=zeros(d+1,1);
for it=1:iters, p=1./(1+exp(-X*w)); g=X.'*(p-y)/n + lam*[0;w(2:end)]; w=w-lr*g; end
end
function p=logreg_pred(X,w), p=1./(1+exp(-X*w)); end
function Zn=addnoise(Z,sigma,seed), rs=RandStream('twister','Seed',seed); Zn=Z+sigma*randn(rs,size(Z)); end
function [tpr,fpr,acc]=rates(p,y,thr)
yh=p>=thr; tpr=mean(yh(y==1)); fpr=mean(yh(y==0)); acc=mean(yh==y);
if isnan(tpr), tpr=0; end, if isnan(fpr), fpr=0; end
end
function a=aucroc(p,y)
pos=p(y==1); neg=p(y==0); if isempty(pos)||isempty(neg), a=NaN; return; end
c=0; for i=1:numel(pos), c=c+sum(pos(i)>neg)+0.5*sum(pos(i)==neg); end, a=c/(numel(pos)*numel(neg));
end
function ap=avgprec(s,y)                                                   % average precision (area under PR, rank form)
[~,o]=sort(s,'descend'); yy=y(o); n1=max(sum(yy),1);
P=cumsum(yy)./(1:numel(yy)).'; ap=sum(P(yy==1))/n1;
end
function [lo,hi]=boot2(s,y,fn,nPerClass,nB)                                % class-balanced cluster bootstrap over deployments
i0=find(y==0); i1=find(y==1); bs=nan(nB,1);
for b=1:nB
  r0=i0(randi(numel(i0),nPerClass,1)); r1=i1(randi(numel(i1),nPerClass,1)); idx=[r0;r1];
  bs(b)=fn(s(idx),y(idx));
end
bs=bs(~isnan(bs)); if isempty(bs), lo=NaN; hi=NaN; else, q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2); end
end
function [fpr,tpr]=roccurve(s,y)
th=unique([-inf; sort(s(:)); inf]); n1=max(sum(y==1),1); n0=max(sum(y==0),1);
tpr=zeros(numel(th),1); fpr=zeros(numel(th),1);
for i=1:numel(th), pr=s>=th(i); tpr(i)=sum(pr&y==1)/n1; fpr(i)=sum(pr&y==0)/n0; end
[fpr,o]=sort(fpr); tpr=tpr(o);
end
function [rec,pre]=prcurve(s,y)
th=unique([sort(s(:)); inf]); n1=max(sum(y==1),1);
rec=zeros(numel(th),1); pre=ones(numel(th),1);
for i=1:numel(th), pr=s>=th(i); tp=sum(pr&y==1); fp=sum(pr&y==0); rec(i)=tp/n1; if tp+fp>0, pre(i)=tp/(tp+fp); end, end
[rec,o]=sort(rec); pre=pre(o);
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
