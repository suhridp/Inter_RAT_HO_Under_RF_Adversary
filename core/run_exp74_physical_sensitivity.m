function R = run_exp74_physical_sensitivity(opts)
% RUN_EXP74_PHYSICAL_SENSITIVITY  Do the headline attack/defence conclusions survive the two
% physical-layer assumptions the critique flags (submission-blocker #2): the ~1% EPRE allocation
% (~20 dB leverage) and the LOS/flat-AWGN propagation (no shadowing)?
% ------------------------------------------------------------------------
% Re-runs the CENTRAL result -- escape-denial RLF, reactive vs integrated RA-BRAHC -- across:
%   (A) EPRE reference-signal allocation fraction in {0.5, 1, 2, 5} %  (both NR and LTE), and
%   (B) added per-UE log-normal SHADOWING on the received power in {0, 4, 8} dB.
% The claim is NOT that the absolute numbers are invariant (EPRE shifts the absolute SINR level),
% but that the DEFENCE CONTRAST (reactive RLF high, integrated RLF low, paired reduction large)
% is robust to these assumptions. If the paired reduction holds across the grid, the conclusion
% does not hinge on the controlled LOS/AWGN/1%-EPRE choices; where it shifts, that is reported.
%
%   R = run_exp74_physical_sensitivity(struct('nDep',10,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
epres=getdef(opts,'epreFrac',[0.005 0.01 0.02 0.05]); shadows=getdef(opts,'shadow_dB',[0 4 8]);
nDep=getdef(opts,'nDep',10); nUE=getdef(opts,'nUEPerDep',20); speeds=[10 12.5 15 17.5 20];
tgtJam=getdef(opts,'tgtJam_dBm',-50); aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000);
armsOff=struct('A2',0,'A3',0); armsFull=struct('A2',1,'A3',1);
nE=numel(epres); nS=numel(shadows); rows={};

fprintf('EXP-74 physical-layer sensitivity | EPRE %s %% | shadow %s dB | escape-denial RLF reactive vs integrated\n', ...
    mat2str(100*epres),mat2str(shadows));
for ie=1:nE, for is=1:nS
  cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
  cfg.measurement.l3Filter.enabled=false;
  cfg.nr.referenceSignal.rsAllocationFraction=epres(ie); cfg.lte.referenceSignal.rsAllocationFraction=epres(ie);
  Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
  Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
  nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t)); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
  P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s; needT=max(1,round(ttt/dt));
  reaC=cell(nDep,1); intC=cell(nDep,1);
  for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=740000+1000*d+100000*ie+10000*is;
    rr=nan(nUE,1); ii=nan(nUE,1);
    for u=1:nUE, uid=off+u; sh=shadows(is)*randn;                         % per-UE shadowing offset (dB)
      ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      ue.nrRSRP_dBm=ue.nrRSRP_dBm+sh; ue.lteRSRP_dBm=ue.lteRSRP_dBm+sh;   % shadowing on received power
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
      tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt); if ~isfinite(tClean), continue; end
      ix=find(t>=tClean,1,'first');
      fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
      Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6; tB2=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t);
      lteJam=atkLTE(cfg,ue,cellLoad,tgtJam,true(N,1),N); tSs=trig(servClean,lteJam,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      rr(u)=rlfHO(brahc_controller_v3(t,servClean,lteJam,tSs,P,[],armsOff),servClean,Qout,T310,t);
      ii(u)=rlfHO(brahc_controller_v3(t,servClean,[lteJam, lteClean],tB2,P,[],armsFull),servClean,Qout,T310,t);
    end
    reaC{d}=fin(rr); intC{d}=fin(ii);
  end
  [mr,~,~]=hb(reaC,nBoot); [mi,~,~]=hb(intC,nBoot); dd=paired(reaC,intC,nBoot);
  fprintf('  EPRE %4.1f%% shadow %d dB : reactive %5.1f%% integrated %5.1f%% | reduction %+5.1f pp [%+.1f,%+.1f]\n', ...
      100*epres(ie),shadows(is),100*mr,100*mi,100*dd.m,100*dd.lo,100*dd.hi);
  rows(end+1,:)={100*epres(ie),shadows(is),100*mr,100*mi,100*dd.m,100*dd.lo,100*dd.hi}; %#ok<AGROW>
end, end
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'epre_pct','shadow_dB','reactive_pct','integrated_pct','reduction_pp','lo','hi'}), ...
    fullfile(out,'EXP74_physical_sensitivity.csv'));
R=struct('rows',{rows});
fprintf(['\n Read: if the paired reduction (reactive-minus-integrated RLF) stays large and positive across the EPRE\n'...
    ' and shadowing grid, the central escape-denial conclusion does NOT hinge on the 1%% EPRE or LOS/AWGN choices.\n'...
    ' Absolute RLF may shift with EPRE (it changes the SINR level); the DEFENCE CONTRAST is what must be robust. Saved EXP74.\n']);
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
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function d=paired(A,B,nBoot)
A=A(:); B=B(:); keep=~cellfun(@isempty,A)&~cellfun(@isempty,B); A=A(keep); B=B(keep); D=numel(A);
if D<2, d=struct('m',NaN,'lo',NaN,'hi',NaN); return; end
dd=zeros(D,1); for k=1:D, dd(k)=mean(A{k}(:))-mean(B{k}(:)); end
m=mean(dd); bs=zeros(nBoot,1); for b=1:nBoot, rs=randi(D,D,1); bs(b)=mean(dd(rs)); end
q=quantile(bs,[.025 .975]); d=struct('m',m,'lo',q(1),'hi',q(2));
end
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
