function R = run_exp56_rsrp_bias(opts)
% RUN_EXP56_RSRP_BIAS  Sensitivity of the RA-BRAHC defence to the RSRP-invariance KEYSTONE
% (reviewer 4): how far can the jammer bias the RSRP estimate before the RSRP-triggered
% defence breaks?
% ------------------------------------------------------------------------
% RA-BRAHC's whole advantage is that its B2 trigger is RSRP-based, and RSRP is ASSUMED
% attack-invariant (the jammer raises the SINR denominator only). But a real receiver's RSRP
% estimator CAN be biased by strong interference. This experiment relaxes the assumption: the
% jammer biases the LTE-neighbour RSRP DOWN by `bias` dB (under the jam), so the RSRP-triggered
% Event B2 is delayed or SUPPRESSED, and measures how the multi-target defence degrades.
%
% Scenario: escape-denial (serving NR declines, LTE target suppressed), the case where
% RA-BRAHC's RSRP trigger matters most. For bias in {0,1,2,3,5} dB:
%   - compute the RSRP-B2 trigger on the BIASED LTE RSRP (per-UE thresholds calibrated to the
%     clean SINR-B2 crossing at bias 0, so bias 0 reproduces the invariant case);
%   - run multi-target RA-BRAHC (jammed primary + clean neighbour) with that trigger;
%   - report RLF rate and the fraction of UEs whose RSRP-B2 is SUPPRESSED by the bias.
% If RLF rises from ~28% (bias 0) toward reactive's ~64% as bias grows, the defence's strength
% is bounded by how invariant RSRP actually is -- quantifying the keystone, not assuming it.
%
%   R = run_exp56_rsrp_bias(struct('nDep',12,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',12); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]); tgtJam=getdef(opts,'tgtJam_dBm',-50);
biases=getdef(opts,'rsrpBias_dB',[0 1 2 3 5]);
aL3=getdef(opts,'l3Coeff',0.1294); gapP=getdef(opts,'gapPeriod_s',0.080); gapDly=getdef(opts,'measDelay_s',0.006);
nBoot=getdef(opts,'nBoot',3000); idBase=getdef(opts,'idBase',410000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s; B=struct();
nB=numel(biases); rlf=cell(nB,nDep); supp=cell(nB,nDep);

fprintf('EXP-56 RSRP-bias sensitivity (defence keystone) | %d dep x %d UEs | target jam %g | bias sweep %s dB\n', ...
    nDep,nUE,tgtJam,mat2str(biases));
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  rr=zeros(nUE,nB); ss=zeros(nUE,nB);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC;
    lteJam=atkLTE(cfg,ue,cellLoad,tgtJam,true(N,1),N);
    servRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    tSINR=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);     % clean SINR-B2 (calibration ref)
    % per-UE RSRP thresholds calibrated so bias 0 reproduces the invariant trigger at tSINR
    if ~isfinite(tSINR), for k=1:nB, rr(u,k)=NaN; ss(u,k)=NaN; end, continue; end
    ix=find(t>=tSINR,1,'first');
    fsR=l3_filter(servRSRP,aL3); [gLteR,~,~,smR]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLteR=l3_gapfilt(gLteR,smR,0.242);
    Th1r=fsR(ix)+Hys+1e-6; Th2r=gLteR(ix)-Hys-1e-6;
    for k=1:nB
      b=biases(k);
      [gLteB,avB,~,smB]=inter_rat_meas_gap(lteRSRP-b,t,gapP,0,gapDly); gLteB=l3_gapfilt(gLteB,smB,0.242);
      tR=b2t(fsR,gLteB,Th1r,Th2r,Hys,avB,max(1,round(ttt/median(diff(t)))),t);   % RSRP-B2 on biased RSRP
      ss(u,k)=~isfinite(tR);                                                       % suppressed by the bias?
      HO=brahc_controller_v2(t,servClean,[lteJam, lteClean],tR,P,B);
      rr(u,k)=rlfHO(HO,servClean,Qout,T310,t);
    end
  end
  for k=1:nB, rlf{k,d}=fin(rr(:,k)); supp{k,d}=fin(ss(:,k)); end
  fprintf('  dep %d (%4.1f m/s) done\n', d, sp);
end

fprintf('\n RA-BRAHC multi-target RLF vs RSRP bias (escape-denial; cluster 95%% CI)\n');
fprintf('  (reference: reactive ~64%%, RA-BRAHC @ bias 0 ~28%%)\n');
rows={};
for k=1:nB
  [m,lo,hi]=hb(rlf(k,:),nBoot); sp_=100*mean(cell2mat(cellfun(@(x)x(:),supp(k,:)','uni',0)));
  fprintf('   bias %2g dB : RLF %5.1f%% [%.1f, %.1f]   RSRP-B2 suppressed %5.1f%%\n', biases(k), 100*m,100*lo,100*hi, sp_);
  rows(end+1,:)={biases(k),100*m,100*lo,100*hi,sp_}; %#ok<AGROW>
end
T=cell2table(rows,'VariableNames',{'rsrp_bias_dB','rlf_pct','lo','hi','suppressed_pct'});
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(T,fullfile(out,'EXP56_rsrp_bias.csv'));
R=struct('T',T);
fprintf(['\n Read: at bias 0 the defence works (RLF ~ its bias-0 value). As the jammer biases RSRP down, the\n'...
    ' RSRP-B2 trigger is increasingly SUPPRESSED and RLF rises toward reactive -- the defence is robust only while\n'...
    ' RSRP stays within ~X dB of invariant. Report that bound; do NOT claim immunity. Saved EXP56.\n']);
end

% ===== helpers ===========================================================
function r=rlfHO(HO,serv,Qout,T310,t)
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
r=double(strcmp(HO.outcome,'RLF') || (~ismember(HO.outcome,{'SUCCESS','REDIRECT'}) && servKilled));
end
function tt=b2t(Ms,Mn,Th1,Th2,Hys,av,need,t)
Ms=Ms(:); Mn=Mn(:); av=logical(av(:)); entry=(Ms+Hys<Th1)&(Mn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for d=rs.', g=grp{d}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
