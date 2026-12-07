function R = run_exp83_cid_roc(opts)
% RUN_EXP83_CID_ROC  Detection-vs-false-alarm (ROC) for the coordinated-interference
% detector (CID), replacing the single 100%/0% point with a curve. For each
% deployment we compute the detector's SUSTAINED cross-UE flagged-fraction peak
% under (a) a blind global jammer and (b) benign congestion at several severities,
% then sweep the decision threshold tau to trace TPR (jam detection) vs FPR
% (congestion false alarm). A detector that separates malice from congestion has
% a threshold band where TPR is high and FPR is ~0.
%   R = run_exp83_cid_roc(struct('nDep',16,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261125),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',16); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
jam=getdef(opts,'tgtJam_dBm',-45); congSet=getdef(opts,'congDrop_dB',[15 20 25]);
taus=getdef(opts,'tauGrid',0.30:0.05:1.00);
hR=getdef(opts,'healthyRSRP_dBm',-67); cS=getdef(opts,'collapseSINR_dB',3);
minEligFrac=getdef(opts,'minEligFrac',0.4); winSec=0.32;
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t));
need=max(1,round(winSec/dt)); minElig=max(5,ceil(minEligFrac*nUE)); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
dutyOn=0.5; period=1.6; nTau=numel(taus); nCg=numel(congSet);
peakJam=nan(nDep,1); peakCong=nan(nDep,nCg);
fprintf('EXP-83 CID ROC | %d dep x %d UEs | jam %g dBm | congestion %s dB | tau %.2f..%.2f\n',...
    nDep,nUE,jam,mat2str(congSet),taus(1),taus(end));
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=830000+1000*d;
  ph=rand*period; gon=(mod((0:N-1)'*dt+ph,period)<dutyOn*period);
  Rj=nan(N,nUE); Sj=nan(N,nUE); Rc=cell(nCg,1); Sc=cell(nCg,1);
  for c=1:nCg, Rc{c}=nan(N,nUE); Sc{c}=nan(N,nUE); end
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [~,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); lteRSRP=ue.lteRSRP_dBm(:);
    Rj(:,u)=lteRSRP; Sj(:,u)=atkLTE(cfg,ue,cellLoad,jam,gon,N);
    for c=1:nCg
      cph=rand*period; con=(mod((0:N-1)'*dt+cph,period)<dutyOn*period);
      Rc{c}(:,u)=lteRSRP; Sc{c}(:,u)=lteC-congSet(c)*double(con);
    end
  end
  peakJam(d)=sustpeak(Rj,Sj,hR,cS,need,minElig);
  for c=1:nCg, peakCong(d,c)=sustpeak(Rc{c},Sc{c},hR,cS,need,minElig); end
  fprintf('  dep %2d done (peakJam %.2f, peakCong@%ddB %.2f)\n',d,peakJam(d),congSet(end),peakCong(d,end));
end
% ROC: TPR(tau)=P(peakJam>=tau); FPR_c(tau)=P(peakCong_c>=tau)
TPR=zeros(nTau,1); FPR=zeros(nTau,nCg);
for i=1:nTau
  TPR(i)=mean(peakJam>=taus(i));
  for c=1:nCg, FPR(i,c)=mean(peakCong(:,c)>=taus(i)); end
end
fprintf('\n CID ROC: TPR (jam detection) and FPR (congestion false alarm) vs threshold tau\n');
fprintf('   tau  | TPR  |'); for c=1:nCg, fprintf(' FPR@%ddB',congSet(c)); end; fprintf('\n');
for i=1:nTau
  fprintf('  %.2f | %.2f |',taus(i),TPR(i)); for c=1:nCg, fprintf('   %.2f ',FPR(i,c)); end; fprintf('\n');
end
% a usable operating point: smallest tau with FPR<=0.05 at the worst congestion
op=find(FPR(:,end)<=0.05,1,'first');
if ~isempty(op), fprintf('\n Operating point tau=%.2f: TPR=%.2f at FPR<=0.05 (worst congestion %ddB)\n',taus(op),TPR(op),congSet(end));
else, fprintf('\n No tau reaches FPR<=0.05 at the worst congestion -- report the full curve.\n'); end
R=struct('tau',taus(:),'TPR',TPR,'FPR',FPR,'congSet',congSet,'peakJam',peakJam,'peakCong',peakCong);
fprintf(' Read: a wide tau band with TPR~1 and FPR~0 is the malice/congestion separation; the\n');
fprintf(' curve (not a single point) is what a reviewer wants. Plot TPR vs FPR for the ROC.\n');
end

% ---- statistic: sustained cross-UE flagged-fraction peak ---------------
function pk=sustpeak(RSRP,SINR,hR,cS,need,minElig)
flag=(RSRP>=hR)&(SINR<=cS); elig=(RSRP>=hR); en=sum(elig,2);
frac=sum(flag,2)./max(1,en); frac(en==0)=0;
N=numel(frac); pk=0;
for n=need:N
    w=frac(n-need+1:n); e=en(n-need+1:n);
    if all(e>=minElig), pk=max(pk,min(w)); end
end
end

% ---- verified shared helpers -------------------------------------------
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
