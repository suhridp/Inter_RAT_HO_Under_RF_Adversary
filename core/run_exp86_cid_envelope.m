function R = run_exp86_cid_envelope(opts)
% RUN_EXP86_CID_ENVELOPE  Operational envelope of the coordinated-interference
% detector (CID): how many concurrent UEs it needs, and how fast it declares
% (reviewer caveat #5). The exp83 ROC fixes U=25; this sweeps the UE count U and
% reports, per U, the malice/congestion separation (TPR at FPR<=0.05) and the
% detection latency at the project's operating threshold tau=0.8. Same statistic
% (sustained cross-UE flagged fraction among healthy-RSRP UEs) and same jam /
% congestion generation as exp83 -- only U varies, so smaller-U results are
% honest sub-samples of the same UE pool.
%
% Why U matters: the flagged fraction is a U-sample estimate; its benign sampling
% spread ~ sqrt(p(1-p)/U). Small U lets congestion fluctuate above threshold
% (false alarms) and lets a partial jam fall below it (misses). This finds the
% smallest U at which the attack fraction (->1) and the benign fraction separate.
%
%   R = run_exp86_cid_envelope(struct('nDep',16))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
Uset=getdef(opts,'Uset',[5 10 20 40 80 160]); Umax=max(Uset);
nDep=getdef(opts,'nDep',16); speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
jam=getdef(opts,'tgtJam_dBm',-45); congSet=getdef(opts,'congDrop_dB',[15 20 25]);
taus=getdef(opts,'tauGrid',0.30:0.05:1.00);
tauOp=getdef(opts,'tauOperating',0.80);                    % project operating point (fig14)
hR=getdef(opts,'healthyRSRP_dBm',-67); cS=getdef(opts,'collapseSINR_dB',3);
winSec=getdef(opts,'winSec',0.32); minEligFrac=getdef(opts,'minEligFrac',0.4);
aL3=0.1294; gapP=0.080; gapDly=0.006;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t));
need=max(1,round(winSec/dt)); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
dutyOn=0.5; period=1.6; nU=numel(Uset); nCg=numel(congSet);

peakJam=nan(nDep,nU); peakCong=nan(nDep,nCg,nU); latJam=nan(nDep,nU);
fprintf('== EXP-86 CID operational envelope ==\n');
fprintf(' U sweep %s | %d dep | jam %g dBm | congestion %s dB | operating tau=%.2f\n',...
    mat2str(Uset),nDep,jam,mat2str(congSet),tauOp);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=860000+1000*d;
  ph=rand*period; gon=(mod((0:N-1)'*dt+ph,period)<dutyOn*period);
  firstOn=find(gon,1,'first'); tJamOn=t(max(1,firstOn));
  Rj=nan(N,Umax); Sj=nan(N,Umax); Rc=cell(nCg,1); Sc=cell(nCg,1);
  for c=1:nCg, Rc{c}=nan(N,Umax); Sc{c}=nan(N,Umax); end
  for u=1:Umax, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [~,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); lteRSRP=ue.lteRSRP_dBm(:);
    Rj(:,u)=lteRSRP; Sj(:,u)=atkLTE(cfg,ue,cellLoad,jam,gon,N);
    for c=1:nCg
      cph=rand*period; con=(mod((0:N-1)'*dt+cph,period)<dutyOn*period);
      Rc{c}(:,u)=lteRSRP; Sc{c}(:,u)=lteC-congSet(c)*double(con);
    end
  end
  for iU=1:nU, U=Uset(iU); cols=1:U; minElig=max(5,ceil(minEligFrac*U));
    peakJam(d,iU)=sustpeak(Rj(:,cols),Sj(:,cols),hR,cS,need,minElig);
    for c=1:nCg, peakCong(d,c,iU)=sustpeak(Rc{c}(:,cols),Sc{c}(:,cols),hR,cS,need,minElig); end
    td=sustdetect(Rj(:,cols),Sj(:,cols),hR,cS,need,minElig,tauOp,t);
    if isfinite(td), latJam(d,iU)=max(0,td - tJamOn); end
  end
  fprintf('  dep %2d done\n',d);
end

% ---- per-U separation and operating point ------------------------------
fprintf('\n UE-count envelope (worst congestion %d dB):\n',congSet(end));
fprintf('   U   | minElig | op tau (FPR<=.05) | TPR@op | FPR@op | med detect latency (ms, tau=%.2f)\n',tauOp);
minUok=NaN;
for iU=1:nU, U=Uset(iU); minElig=max(5,ceil(minEligFrac*U));
  % TPR/FPR vs tau for this U
  TPR=arrayfun(@(tt) mean(peakJam(:,iU)>=tt), taus);
  FPRw=arrayfun(@(tt) mean(peakCong(:,nCg,iU)>=tt), taus);
  op=find(FPRw<=0.05,1,'first');
  if isempty(op), optau=NaN; tprop=NaN; fprop=NaN;
  else, optau=taus(op); tprop=TPR(op); fprop=FPRw(op); end
  medLat=1e3*median(latJam(:,iU),'omitnan');
  fprintf('  %4d |   %3d   |       %s        |  %s  |  %s  |   %s\n', U, minElig, ...
     fmtt(optau), fmtp(tprop), fmtp(fprop), fmt(medLat));
  % reliability bar: TPR>=0.99 at some tau whose FPR<=0.01
  tauStrict=find(arrayfun(@(tt) mean(peakCong(:,nCg,iU)>=tt),taus)<=0.01,1,'first');
  if ~isempty(tauStrict)
     if mean(peakJam(:,iU)>=taus(tauStrict))>=0.99 && isnan(minUok), minUok=U; end
  end
end

% ---- detection-latency floor vs sustained window (at U=Umax) -----------
fprintf('\n Detection latency vs sustained window (U=%d, tau=%.2f):\n',Umax,tauOp);
fprintf('   winSec | need | med latency (ms) | TPR | FPR@%ddB\n',congSet(end));
for w=getdef(opts,'winSet',[0.16 0.32 0.64])
  nd=max(1,round(w/dt)); lat=nan(nDep,1); pj=nan(nDep,1); pc=nan(nDep,1);
  for d=1:nDep, off=860000+1000*d; sp=speeds(mod(d-1,numel(speeds))+1);
    ph=rand*period; gon=(mod((0:N-1)'*dt+ph,period)<dutyOn*period); tJamOn=t(max(1,find(gon,1,'first')));
    Rj=nan(N,Umax); Sj=nan(N,Umax); Rk=nan(N,Umax); Sk=nan(N,Umax);
    for u=1:Umax, uid=off+u;
      ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [~,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); lr=ue.lteRSRP_dBm(:);
      Rj(:,u)=lr; Sj(:,u)=atkLTE(cfg,ue,cellLoad,jam,gon,N);
      cph=rand*period; con=(mod((0:N-1)'*dt+cph,period)<dutyOn*period); Rk(:,u)=lr; Sk(:,u)=lteC-congSet(end)*double(con);
    endR = run_exp105_pingpong_taxonomy(struct('nDep',24,'nUEPerDep',20));
    me=max(5,ceil(minEligFrac*Umax));
    td=sustdetect(Rj,Sj,hR,cS,nd,me,tauOp,t); if isfinite(td), lat(d)=1e3*max(0,td-tJamOn); end
    pj(d)=double(sustpeak(Rj,Sj,hR,cS,nd,me)>=tauOp); pc(d)=double(sustpeak(Rk,Sk,hR,cS,nd,me)>=tauOp);
  end
  fprintf('   %.2f  |  %3d | %s | %s | %s\n', w, nd, fmt(median(lat,'omitnan')), fmtp(mean(pj)), fmtp(mean(pc)));
end

if isnan(minUok), fprintf('\n VERDICT: no swept U reaches TPR>=0.99 at FPR<=0.01 -- report the envelope and raise U.\n');
else, fprintf('\n VERDICT: CID separates malice from congestion (TPR>=0.99, FPR<=0.01) from U>=%d concurrent UEs;\n',minUok);
      fprintf('  below that the U-sample flagged fraction is too noisy. Latency floor ~ winSec (sustained-window).\n'); end
R=struct('Uset',Uset(:),'peakJam',peakJam,'peakCong',peakCong,'latencyJam_s',latJam,'tauGrid',taus(:),'minU_reliable',minUok);
end

% ===== statistic + helpers (shared with exp83) ==========================
function pk=sustpeak(RSRP,SINR,hR,cS,need,minElig)
flag=(RSRP>=hR)&(SINR<=cS); elig=(RSRP>=hR); en=sum(elig,2);
frac=sum(flag,2)./max(1,en); frac(en==0)=0; N=numel(frac); pk=0;
for n=need:N, w=frac(n-need+1:n); e=en(n-need+1:n); if all(e>=minElig), pk=max(pk,min(w)); end, end
end
function td=sustdetect(RSRP,SINR,hR,cS,need,minElig,tau,t)
flag=(RSRP>=hR)&(SINR<=cS); elig=(RSRP>=hR); en=sum(elig,2);
frac=sum(flag,2)./max(1,en); frac(en==0)=0; N=numel(frac); run=0; td=Inf;
for n=1:N
  hot=(frac(n)>=tau)&&(en(n)>=minElig); if hot, run=run+1; else, run=0; end
  if run>=need, td=t(n); return; end
end
end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function s=fmt(x), if isnan(x), s=' n/a '; else, s=sprintf('%5.0f',x); end, end
function s=fmtt(x), if isnan(x), s=' n/a '; else, s=sprintf('%.2f',x); end, end
function s=fmtp(x), if isnan(x), s=' n/a'; else, s=sprintf('%.2f',x); end, end
