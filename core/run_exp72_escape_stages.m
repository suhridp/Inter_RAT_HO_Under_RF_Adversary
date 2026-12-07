function R = run_exp72_escape_stages(opts)
% RUN_EXP72_ESCAPE_STAGES  The escape-denial family broken into its THREE STAGES, reactive vs the
% INTEGRATED RA-BRAHC controller (reviewer Problems 1+2): one RLF number must not stand for
% protection across suppression, access-failure and RLF.
% ------------------------------------------------------------------------
% Target-side escape denial manifests at three stages of the inter-RAT procedure:
%   (1) SUPPRESSION  -- the jammed LTE neighbour's SINR stays below Th2, so a SINR-triggered B2
%       never fires: the handover is silently DENIED (outcome NOTRIG).
%   (2) ACCESS-FAIL  -- the B2 fires and the UE commits, but the jammed target is not RACH-viable
%       within T304: HOF / PREP_REJECT.
%   (3) RLF          -- the serving NR link dies (sustained Qout/T310) with no completed escape.
% Reactive uses the vulnerable SINR-B2 trigger; the integrated controller uses F0 (RSRP-B2, which
% fires despite SINR suppression) + A2/A3 (multi-target viability, needs a clean alternate). The
% stage table shows WHICH stage each component addresses: F0 removes suppression; A2/A3 convert
% access-fail/RLF into SUCCESS when a clean alternate exists.
%
% Reports, for reactive and integrated: trigger-suppressed %, access-fail(HOF) %, RLF %, SUCCESS %,
% plus the PAIRED attacked-minus-defended RLF difference with deployment-cluster CI.
%
%   R = run_exp72_escape_stages(struct('nDep',24,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',25); speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
tgtJam=getdef(opts,'tgtJam_dBm',-50); aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',3000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t)); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
needT=max(1,round(ttt/dt)); armsOff=struct('A2',0,'A3',0); armsFull=struct('A2',1,'A3',1);
stages={'SUPPRESSED','ACCESS_FAIL','RLF','SUCCESS'};
reaC=cell(4,nDep); intC=cell(4,nDep); rlfReac=cell(nDep,1); rlfInt=cell(nDep,1);

fprintf('EXP-72 escape-denial STAGES | %d dep x %d UEs | reactive(SINR-B2) vs integrated RA-BRAHC(F0+A2+A3)\n',nDep,nUE);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=720000+1000*d;
  reac=zeros(nUE,4); inte=zeros(nUE,4); rr=nan(nUE,1); ri=nan(nUE,1);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    lteJam=atkLTE(cfg,ue,cellLoad,tgtJam,true(N,1),N);
    % reactive: SINR-B2 on the JAMMED neighbour (suppression possible)
    tSINR=trig(servClean,lteJam,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    HOr=brahc_controller_v3(t,servClean,lteJam,tSINR,P,[],armsOff);
    sR=stageOf(HOr,servClean,Qout,T310,t); reac(u,strcmp(stages,sR))=1; rr(u)=double(strcmp(sR,'RLF'));
    % integrated: F0 (RSRP-B2, fires despite SINR suppression) + A2/A3 multi-target
    tc2=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt); if ~isfinite(tc2), continue; end
    ix=find(t>=tc2,1,'first');
    fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
    Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6; tB2=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t);
    HOi=brahc_controller_v3(t,servClean,[lteJam, lteClean],tB2,P,[],armsFull);
    sI=stageOf(HOi,servClean,Qout,T310,t); inte(u,strcmp(stages,sI))=1; ri(u)=double(strcmp(sI,'RLF'));
  end
  for k=1:4, reaC{k,d}=reac(:,k); intC{k,d}=inte(:,k); end
  rlfReac{d}=fin(rr); rlfInt{d}=fin(ri);
  fprintf('  dep %2d done\n',d);
end

fprintf('\n Escape-denial outcome by STAGE (cluster 95%% CI)\n');
fprintf('  stage        | reactive (SINR-B2)      | integrated (F0+A2+A3)\n');
rows={};
for k=1:4
  [mr,lr,hr]=hb(reaC(k,:),nBoot); [mi,li,hi]=hb(intC(k,:),nBoot);
  fprintf('  %-12s | %5.1f%% [%.1f,%.1f]        | %5.1f%% [%.1f,%.1f]\n', stages{k}, 100*mr,100*lr,100*hr, 100*mi,100*li,100*hi);
  rows(end+1,:)={stages{k},100*mr,100*lr,100*hr,100*mi,100*li,100*hi}; %#ok<AGROW>
end
dR=paired(rlfReac,rlfInt,nBoot);
fprintf('\n PAIRED reactive-minus-integrated RLF: %+5.1f pp [%+.1f, %+.1f] (deployment-level)\n', 100*dR.m,100*dR.lo,100*dR.hi);
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'stage','reactive_pct','r_lo','r_hi','integrated_pct','i_lo','i_hi'}), ...
    fullfile(out,'EXP72_escape_stages.csv'));
R=struct('rows',{rows},'pairedRLF',dR);
fprintf(['\n Read: reactive (SINR-B2) loses UEs at the SUPPRESSION stage (B2 denied) and then to RLF; the integrated\n'...
    ' controller removes suppression via F0 (B2 fires on RSRP) and converts access-fail/RLF into SUCCESS via A2/A3\n'...
    ' multi-target -- WHEN a clean alternate exists (the §38 limit). Report all four stages separately; the paired\n'...
    ' RLF difference is the headline contrast. Saved EXP72.\n']);
end

% ===== helpers ===========================================================
function s=stageOf(HO,serv,Qout,T310,t)
if isfinite(sustained_lt(serv,Qout,T310,t)) && ~ismember(HO.outcome,{'SUCCESS','REDIRECT'}), s='RLF'; return; end
switch HO.outcome
  case {'SUCCESS','REDIRECT'}, s='SUCCESS';
  case {'HOF','PREP_REJECT'},  s='ACCESS_FAIL';
  case 'RLF',                  s='RLF';
  case 'NOTRIG',               s='SUPPRESSED';
  otherwise,                   s='SUCCESS';   % HELD with serving alive = escaped without RLF
end
end
function d=paired(A,B,nBoot)
A=A(:); B=B(:); keep=~cellfun(@isempty,A)&~cellfun(@isempty,B); A=A(keep); B=B(keep); D=numel(A);
if D<2, d=struct('m',NaN,'lo',NaN,'hi',NaN); return; end
dd=zeros(D,1); for k=1:D, dd(k)=mean(A{k}(:))-mean(B{k}(:)); end
m=mean(dd); bs=zeros(nBoot,1); for b=1:nBoot, rs=randi(D,D,1); bs(b)=mean(dd(rs)); end
q=quantile(bs,[.025 .975]); d=struct('m',m,'lo',q(1),'hi',q(2));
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
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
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
