function R = run_exp59_timed_jam_success(opts)
% RUN_EXP59_TIMED_JAM_SUCCESS  The GRU's single fair test before Rel-19 is locked (reviewer 1):
% does the GRU's long lead convert to HANDOVER SUCCESS under a TIMED jam window, where exp55's
% HO-delay metric is blind?
% ------------------------------------------------------------------------
% Mechanism (the reviewer's caveat, modelled honestly): P-CHO executes on the MEASURED B2, not
% the prediction. The prediction only governs PRE-ADMISSION (the prep stage). So a controller's
% exposure splits in two:
%   PREP stage  : admit/reserve the target over [t_predict, t_predict+T_prep]. Earlier prediction
%                 moves this window away from the handover instant -> a jam aimed near the HO is
%                 less likely to catch it. This is the ONLY place the GRU's lead can help.
%   ACCESS stage: RACH on the target over the execution window. P-CHO (prep pre-done) has a SHORT
%                 execution window; reactive has the full one. GRU and rule share the SAME P-CHO
%                 access window -> the lead gives NO access-stage advantage.
% The jammer aims at the HO with a timing error delta (it cannot know the UE's exact HO instant);
% we sweep delta over the attacker's uncertainty window and measure handover success for
% GRU (predict=GRU) vs rule (predict=serving-threshold) vs reactive, success = prep clean AND
% access clean under the timed jam.
%
% Two clean outcomes: (a) GRU success >> rule -> the lead earns Rel-19 by substance, keep it;
% (b) GRU success ~ rule (the lead only shrinks a tiny prep window both already clear) -> demote
% AI/ML to supporting with full confidence, having given it its strongest test.
%
%   R = run_exp59_timed_jam_success(struct('horizon',25,'nDep',4,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
K=getdef(opts,'horizon',25); nGroups=getdef(opts,'nGroups',120); epochs=getdef(opts,'epochs',25);
nDep=getdef(opts,'nDep',4); nUE=getdef(opts,'nUEPerDep',25); jam=getdef(opts,'jam_dBm',-55);
unc=getdef(opts,'timingUnc_s',0.6); dstep=getdef(opts,'deltaStep_s',0.05); jamDur=getdef(opts,'jamDur_s',0.30);
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
aL3=0.1294; gapP=0.080; gapDly=0.006; pThresh=getdef(opts,'pThresh',0.5); idBase=getdef(opts,'idBase',590000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false;
Tprep=P.T_prep_s; cmdLeadRe=P.T_decision_s+P.T_prep_s+P.T_cmd_s; cmdShortPcho=P.T_cmd_s; T304=P.T304_s;
admitS=P.admitSINR_dB; admitD=P.admitDwell_s; accS=P.accessSINR_dB; accD=P.accessDwell_s;
deltas=(-unc:dstep:unc); nD=numel(deltas);
art=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts');

mp=fullfile(art,sprintf('event_predictor_K%d.mat',K));
if exist(mp,'file'), fprintf('EXP-59: loading GRU K=%d from %s\n',K,mp);
else, fprintf('EXP-59: training GRU K=%d (none found)\n',K); train_event_predictor(nGroups,epochs,mp,K); end
Sm=load(mp,'model'); model=Sm.model;

gG=cell(nDep,1); gR=cell(nDep,1); gE=cell(nDep,1);              % per-UE avg-over-delta success
curveG=zeros(nD,1); curveR=zeros(nD,1); curveE=zeros(nD,1); nCurve=0;
leadML=[]; leadNM=[];
fprintf('EXP-59 timed-jam success | K=%d (%.0f ms) | %d dep x %d UEs | delta +-%.1f s, jamDur %.2f s\n', ...
    K,40*K,nDep,nUE,unc,jamDur);
for d=1:nDep, sp=[12.5 15 17.5 20]; sp=sp(mod(d-1,4)+1); off=idBase+1000*d;
  sG=nan(nUE,1); sR=nan(nUE,1); sE=nan(nUE,1);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:)); servClean=nrC(:,sc);
    tMeas=trig(servClean,lteC,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    if ~isfinite(tMeas), continue; end
    [~,tML]=predict_event_times(model,ue.nrRSRP_dBm(:,sc),ue.lteRSRP_dBm(:),servClean,lteC,t,aL3,gapP,gapDly,pThresh);
    fServ=l3_filter(servClean,aL3); ixn=find(fServ<(Th1-Hys),1,'first'); tNM=Inf; if ~isempty(ixn), tNM=t(ixn); end
    if ~isfinite(tML), tML=tNM; end                           % fall back to rule if no GRU event
    if isfinite(tML), leadML(end+1)=tMeas-tML; end %#ok<AGROW>
    if isfinite(tNM), leadNM(end+1)=tMeas-tNM; end %#ok<AGROW>
    accWinRe=[tMeas+cmdLeadRe, tMeas+cmdLeadRe+T304];          % reactive: full execution window
    accWinPc=[tMeas+cmdShortPcho, tMeas+cmdShortPcho+T304];    % P-CHO: short execution window (prep pre-done)
    okG=zeros(nD,1); okR=zeros(nD,1); okE=zeros(nD,1);
    for j=1:nD
      jm=(t>=tMeas+deltas(j)) & (t<tMeas+deltas(j)+jamDur);    % timed jam window on the LTE target
      lv=atkLTE(cfg,ue,cellLoad,jam,jm,N);
      prepG=clean_in(lv,admitS,admitD,t,tML,     tML+Tprep);
      prepR=clean_in(lv,admitS,admitD,t,tNM,     tNM+Tprep);
      prepE=clean_in(lv,admitS,admitD,t,tMeas,   tMeas+Tprep);
      accPc=clean_in(lv,accS,  accD,  t,accWinPc(1),accWinPc(2));
      accRe=clean_in(lv,accS,  accD,  t,accWinRe(1),accWinRe(2));
      okG(j)=prepG&&accPc; okR(j)=prepR&&accPc; okE(j)=prepE&&accRe;
    end
    sG(u)=mean(okG); sR(u)=mean(okR); sE(u)=mean(okE);
    curveG=curveG+okG; curveR=curveR+okR; curveE=curveE+okE; nCurve=nCurve+1;
  end
  gG{d}=fin(sG); gR{d}=fin(sR); gE{d}=fin(sE);
  fprintf('  dep %d (%4.1f m/s): GRU %.3f  rule %.3f  reactive %.3f\n', d,sp,nmean(sG),nmean(sR),nmean(sE));
end
curveG=curveG/max(nCurve,1); curveR=curveR/max(nCurve,1); curveE=curveE/max(nCurve,1);

fprintf('\n lead time: GRU %.0f ms | rule %.0f ms  (sanity: GRU should lead by >>)\n', 1e3*nmean(leadML),1e3*nmean(leadNM));
fprintf(' HO success under timed jam, averaged over attacker timing error (cluster 95%% CI)\n');
[mG,lG,hG]=hb(gG,3000); [mR,lR,hR]=hb(gR,3000); [mE,lE,hE]=hb(gE,3000);
fprintf('   GRU P-CHO : %5.1f%% [%.1f, %.1f]\n', 100*mG,100*lG,100*hG);
fprintf('   rule P-CHO: %5.1f%% [%.1f, %.1f]\n', 100*mR,100*lR,100*hR);
fprintf('   reactive  : %5.1f%% [%.1f, %.1f]\n', 100*mE,100*lE,100*hE);
dGR=paired_delta(gG,gR,3000); dPE=paired_delta(gR,gE,3000);
fprintf('\n   GRU - rule   : %+5.1f pp [%+.1f, %+.1f]   (the Rel-19 question: does the LEAD earn success?)\n', 100*dGR.m,100*dGR.lo,100*dGR.hi);
fprintf('   P-CHO - react: %+5.1f pp [%+.1f, %+.1f]   (the PROCEDURE win, independent of ML)\n', 100*dPE.m,100*dPE.lo,100*dPE.hi);
[wG,argG]=min(curveG); [wR,argR]=min(curveR); [wE,argE]=min(curveE);
fprintf('\n worst-case jam timing (optimal attacker, min over delta):\n');
fprintf('   GRU %.2f @ %+.2fs | rule %.2f @ %+.2fs | reactive %.2f @ %+.2fs\n', wG,deltas(argG),wR,deltas(argR),wE,deltas(argE));
earns = dGR.lo > 0.05;    % GRU beats rule by >5 pp with CI clear of it?
fprintf('   -> %s\n', tern(earns,'GRU earns Rel-19 by substance: KEEP','GRU does NOT beat the rule on success: DEMOTE AI/ML'));
T=cell2table({ 'GRU_pcho',100*mG,100*lG,100*hG; 'rule_pcho',100*mR,100*lR,100*hR; 'reactive',100*mE,100*lE,100*hE }, ...
    'VariableNames',{'controller','success_pct','lo','hi'});
writetable(T,fullfile(art,'EXP59_timed_jam_success.csv'));
Tc=array2table([deltas(:) curveG curveR curveE],'VariableNames',{'delta_s','GRU','rule','reactive'});
writetable(Tc,fullfile(art,'EXP59_success_curve.csv'));
R=struct('T',T,'curve',Tc);
fprintf(['\n Read: if GRU-rule is a clear positive band, the 2.4 s lead buys handover SUCCESS that HO-delay could not\n'...
    ' see -> the AI/ML layer is load-bearing and Rel-19 stands by substance. If GRU-rule straddles 0 (the lead only\n'...
    ' shrinks a prep window the rule already clears, and the shared access window is the real exposure), demote AI/ML\n'...
    ' to supporting with confidence. Either way the number, not the argument, decides. Saved EXP59.\n']);
end

% ===== helpers ===========================================================
function ok=clean_in(x,thr,dwell,t,t0,t1)   % true if x stays >= thr for `dwell` somewhere in [t0,t1]
x=x(:); dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0; ok=false;
for n=1:numel(t)
  if t(n)<t0, continue; end, if t(n)>t1, break; end
  if x(n)>=thr, run=run+1; else, run=0; end, if run>=need, ok=true; return; end
end
end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function d=paired_delta(A,B,nBoot)
A=A(:); B=B(:); keep=~cellfun(@isempty,A)&~cellfun(@isempty,B); A=A(keep); B=B(keep); D=numel(A); dd=zeros(D,1);
for k=1:D, dd(k)=mean(A{k}(:))-mean(B{k}(:)); end
m=mean(dd); bs=zeros(nBoot,1); for b=1:nBoot, rs=randi(D,D,1); bs(b)=mean(dd(rs)); end
q=quantile(bs,[.025 .975]); d=struct('m',m,'lo',q(1),'hi',q(2));
end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for d=rs.', g=grp{d}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function m=nmean(x), x=x(isfinite(x)); if isempty(x), m=NaN; else, m=mean(x); end, end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function s=tern(c,a,b), if c, s=a; else, s=b; end, end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
