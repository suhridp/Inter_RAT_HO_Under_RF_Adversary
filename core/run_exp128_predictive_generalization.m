function R = run_exp128_predictive_generalization(opts)
%RUN_EXP128_PREDICTIVE_GENERALIZATION  Does the predictive-CHO attack-cost result (exp122) survive
% out of the in-distribution / forward / healthy-start / clean regime? Re-runs the D_min comparison
% (reactive / CHO / pred-CHO) across the axes a reviewer challenges and asks whether (a) the ordering
% D_min(reactive) >= D_min(pred-CHO) is PRESERVED and (b) the ~3x ratio stays in a stable band:
%   C0 baseline (forward, healthiest onset, clean)   -- reproduces exp122
%   C1 edge-roam trajectory (out-of-distribution geometry)
%   C2 random healthy onset (not the single healthiest)
%   C3 measurement noise (predictor input perturbed)
%   C4 report delay (predictor sees delayed measurements)
%   C5 / C6 TTT 640 / 160 ms (trigger-timescale axis)
%   C7 combined stress (roam + random onset + noise + delay)
% The forecast horizon H is fixed by the trained predictor (varying it needs retraining); TTT is the
% proxy for the trigger-timescale axis. Reuses the exp122 engine (helpers copied verbatim).
%
%   run_exp128_predictive_generalization(struct('nDep',12))   % full
%   run_exp128_predictive_generalization(struct('quick',true))% smoke (nDep=2)
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261204),'twister');
root=fileparts(mfilename('fullpath')); art=fullfile(root,'artifacts');
mp=getdef(opts,'modelPath',fullfile(art,'event_predictor_lstm_K10.mat'));
if ~exist(mp,'file'), error('exp128:model','LSTM predictor not found at %s -- run exp118/train first.',mp); end
S=load(mp); model=S.model; gate=getdef(opts,'predGate',0.5);
H=model.H; muN=model.normalization.mu(:); sgN=model.normalization.sg(:);
cfg=config_expo1(); cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
epre=0.10; cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
quick=getdef(opts,'quick',false);
nDep=getdef(opts,'nDep', tern(quick,2,12)); nUE=getdef(opts,'nUEPerDep', tern(quick,4,12));
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',45); standoff=20; jamH=1.5;
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006;
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); tttBase=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s;
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;
pvN=eirp-umi_los_pathloss(max(standoff,10),fcNR,jamH,ueH,hE);
execLat=0.050; Dlist=[0.08 0.16 0.24 0.32 0.40 0.56 0.72 1.00]; nD=numel(Dlist);

% conditions: {name, traj, onset, measNoise_dB, reportDelay_samp, ttt_s}
C = {
 struct('name','C0 baseline (fwd,healthy,clean)','traj','fwd', 'onset','best','noise',0,'delay',0,'ttt',tttBase)
 struct('name','C1 edge-roam trajectory (OOD)',  'traj','roam','onset','best','noise',0,'delay',0,'ttt',tttBase)
 struct('name','C2 random healthy onset',        'traj','fwd', 'onset','rand','noise',0,'delay',0,'ttt',tttBase)
 struct('name','C3 measurement noise 2 dB',      'traj','fwd', 'onset','best','noise',2,'delay',0,'ttt',tttBase)
 struct('name','C4 report delay 3 samp',         'traj','fwd', 'onset','best','noise',0,'delay',3,'ttt',tttBase)
 struct('name','C5 TTT 640 ms',                  'traj','fwd', 'onset','best','noise',0,'delay',0,'ttt',0.640)
 struct('name','C6 TTT 160 ms',                  'traj','fwd', 'onset','best','noise',0,'delay',0,'ttt',0.160)
 struct('name','C7 combined (roam+rand+noise+delay)','traj','roam','onset','rand','noise',2,'delay',3,'ttt',tttBase)
};
nCond=numel(C);
fprintf('EXP-128 predictive-cost GENERALIZATION | %d dep x %d UE | P_v %.1f dBm | %d conditions\n',nDep,nUE,pvN,nCond);
fprintf('  %-34s | Dmin react/CHO/pred (s) | ratio react/pred [CI] | order-preserved\n','condition');
rows={};
for ci=1:nCond, cc=C{ci}; needT=max(1,round(cc.ttt/dt));
  DR=cell(nDep,1); DC=cell(nDep,1); DP=cell(nDep,1);
  for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=1280000+10000*ci+1000*d;
    dr=nan(nUE,1); dc=nan(nUE,1); dp=nan(nUE,1);
    for u=1:nUE, uid=off+u;
      if strcmp(cc.traj,'roam'), tr=w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp));
      else,                      tr=w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)); end
      ue=w2_build_multicell_env(cfg,tr,uid);
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      servClean=nrC(:,sc); nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
      nrSc=l3_filter(servClean,aL3); lteSc=gapfilt(lteC,t,gapP,gapDly,aL3gap);
      servJam=atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc);
      tNatB2=firstrun((nrSc+Hys<Th1)&(lteSc-Hys>Th2),needT,t);
      cand=find(t>=0.5 & t<=t(end)-1.5 & servClean>Th1+3 & lteC>Th2);
      if isempty(cand), continue; end
      if isfinite(tNatB2), cand=cand(t(cand)<tNatB2-1.5); end
      if isempty(cand), continue; end
      if strcmp(cc.onset,'rand'), i0=cand(randi(numel(cand))); else, [~,mi]=max(servClean(cand)); i0=cand(mi); end
      t0=t(i0);
      cR=Inf; cC=Inf; cP=Inf;
      for k=1:nD, D=Dlist(k); win=(t>=t0)&(t<=t0+D);
        servA=servClean; servA(win)=servJam(win); nrSa=l3_filter(servA,aL3);
        tFire=firstrun_after((nrSa+Hys<Th1)&(lteSc-Hys>Th2),needT,t,t0);
        Smat=[nrRSRP, lteRSRP, nrSa, lteSc];                                 % predictor input stream
        if cc.noise>0, Smat=Smat + cc.noise*randn(size(Smat)); end           % measurement noise (dB)
        if cc.delay>0, Smat=[repmat(Smat(1,:),cc.delay,1); Smat(1:end-cc.delay,:)]; end  % report delay
        [p,tend]=cho_predict(model,Smat,H,muN,sgN,t);
        tpc=tend(find((p(:)>gate)&(tend(:)>=t0),1,'first'));
        if isfinite(tFire) && tFire<=t0+D, cC=min(cC,D); end
        if isfinite(tFire) && (tFire+execLat)<=t0+D, cR=min(cR,D); end
        if ~isempty(tpc) && tpc<=t0+D, cP=min(cP,D); end
      end
      dr(u)=cR; dc(u)=cC; dp(u)=cP;
    end
    DR{d}=dr(~isnan(dr)); DC{d}=dc(~isnan(dc)); DP{d}=dp(~isnan(dp));
  end
  mR=medp(DR); mC=medp(DC); mP=medp(DP); ratio=mR/max(mP,eps);
  [rlo,rhi,ordFrac]=ratioboot(DR,DP);
  fprintf('  %-34s | %5s / %5s / %5s        | %.2f [%.2f,%.2f]         | %.0f%%\n',...
     cc.name, ns(mR), ns(mC), ns(mP), ratio, rlo, rhi, 100*ordFrac);
  rows(end+1,:)={cc.name, mR, mC, mP, ratio, rlo, rhi, 100*ordFrac}; %#ok<AGROW>
end
out=art; if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'condition','Dmin_react_s','Dmin_CHO_s','Dmin_pred_s',...
   'ratio_react_pred','ratio_lo','ratio_hi','order_preserved_pct'}),fullfile(out,'EXP128_generalization.csv'));
R=struct('rows',{rows});
fprintf(['\n Read: the predictive attack-cost result GENERALIZES iff across every condition (a) the ordering\n'...
  ' D_min(reactive) >= D_min(pred-CHO) is preserved (order-preserved ~100%%) and (b) the ratio stays in a\n'...
  ' stable band (~2-4x) rather than collapsing to ~1. Conditions where the ratio -> 1 are where predictive\n'...
  ' commitment is NO cheaper to attack -- report those honestly; they BOUND the headline instead of\n'...
  ' overturning it. H (forecast horizon) is fixed by the trained predictor; TTT is the timescale proxy.\n'...
  ' Saved EXP128.\n']);
end

% ===== helpers (copied verbatim from exp122) =============================
function [p,tend]=cho_predict(model,Smat,H,muN,sgN,t)
N=size(Smat,1); nw=N-H+1; Xw=zeros(4,nw,H,'single');
for i=1:nw, Xw(:,i,:)=reshape(Smat(i:i+H-1,:).',[4 1 H]); end
Xw=(Xw-reshape(single(muN),[4 1 1]))./reshape(single(sgN),[4 1 1]);
Y=predict(model.net,dlarray(Xw,'CBT')); p=double(gather(extractdata(Y))); p=p(:).';
tend=t((H:N)); tend=tend(:).';
end
function s=gapfilt(lte,t,gapP,gapDly,aL3gap)
l0=l3_filter(lte,0.1294); [mg,~,~,sm]=inter_rat_meas_gap(l0,t,gapP,0,gapDly); s=l3_gapfilt(mg,sm,aL3gap);
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function tt=firstrun(c,need,t), c=c(:); run=0; tt=Inf; for n=1:numel(c), if c(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end, end
function tt=firstrun_after(c,need,t,t0), c=c(:)&(t(:)>=t0); run=0; tt=Inf; for n=1:numel(c), if c(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end, end
function m=medp(C), v=cell2mat(cellfun(@(x)x(:),C(:),'uni',0)); v=v(isfinite(v)); if isempty(v), m=NaN; else, m=median(v); end, end
function [lo,hi,ordFrac]=ratioboot(DR,DP)
nBoot=2000; D=numel(DR); op=zeros(D,1);
for d=1:D, a=median(DR{d}(isfinite(DR{d}))); b=median(DP{d}(isfinite(DP{d})));
  if isempty(a)||isnan(a), a=Inf; end, if isempty(b)||isnan(b), b=Inf; end, op(d)=double(a>=b); end
ordFrac=mean(op);
bs=nan(nBoot,1);
for k=1:nBoot, rs=randi(D,D,1); vr=[]; vp=[]; for d=rs.', vr=[vr; DR{d}(:)]; vp=[vp; DP{d}(:)]; end %#ok<AGROW>
  vr=vr(isfinite(vr)); vp=vp(isfinite(vp));
  if ~isempty(vr)&&~isempty(vp), bs(k)=median(vr)/max(median(vp),eps); end, end
q=quantile(bs(~isnan(bs)),[.025 .975]); lo=q(1); hi=q(2);
end
function s=ns(x), if isnan(x)||~isfinite(x), s='  inf'; else, s=sprintf('%.2f',x); end, end
function y=tern(c,a,b), if c, y=a; else, y=b; end, end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
