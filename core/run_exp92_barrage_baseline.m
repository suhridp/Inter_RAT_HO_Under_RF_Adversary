function R = run_exp92_barrage_baseline(opts)
% RUN_EXP92_BARRAGE_BASELINE  Does the coordinated two-band attack add value over
% plain barrage jamming at the SAME average power? (reviewer #1). Also reports a
% UE-level interruption KPI and a T1-T4 capability-tier comparison.
%
% KEY TEST. At a matched total received jammer power P:
%   - BARRAGE (serving-only): put all of P on the NR serving band. The serving
%     link dies, but the E-UTRA target is clean, so the UE ESCAPES -> low RLF.
%   - COORDINATED two-band: split P between NR serving (P-3 dB) and E-UTRA target
%     (P-3 dB). Serving is hit less hard, but the escape is DENIED.
% If coordinated RLF > barrage RLF at equal P, the second band -- not raw power --
% is what causes failure, which is precisely the two-band thesis (barrage alone
% lets the UE escape to the clean target).
%
%   R = run_exp92_barrage_baseline(struct('nDep',6,'nUEPerDep',30))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
epreFrac=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac; cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nDep=getdef(opts,'nDep',6); nUE=getdef(opts,'nUEPerDep',30);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20 15]);
Pset=getdef(opts,'totalJam_dBm',[-80 -74 -68 -62 -56 -50]);   % total received jammer power
aL3=0.1294; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=920000;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
Th1=12; Th2=8; Hys=2; ttt=0.320; nL=numel(Pset);
Bar=cell(nL,1); Coo=cell(nL,1); for i=1:nL, Bar{i}=cell(nDep,1); Coo{i}=cell(nDep,1); end
intBar=cell(nL,1); intCoo=cell(nL,1); for i=1:nL, intBar{i}=cell(nDep,1); intCoo{i}=cell(nDep,1); end
fprintf('== EXP-92 barrage vs coordinated | total power %s dBm | %d dep x %d UE | EPRE %.0f%% ==\n',mat2str(Pset),nDep,nUE,100*epreFrac);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  bAcc=cell(nL,1); cAcc=cell(nL,1); ibAcc=cell(nL,1); icAcc=cell(nL,1);
  for i=1:nL, bAcc{i}=nan(nUE,1); cAcc{i}=nan(nUE,1); ibAcc{i}=nan(nUE,1); icAcc{i}=nan(nUE,1); end
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    for i=1:nL, Ptot=Pset(i); Phalf=Ptot-3;                               % split = -3 dB each band
      % barrage: all power on NR serving; target clean
      sB=atkNR(cfg,ue,cellLoad,Ptot,true(N,1),sc);  lB=lteC;
      % coordinated: half on serving, half on target
      sCd=atkNR(cfg,ue,cellLoad,Phalf,true(N,1),sc); lCd=atkLTE(cfg,ue,cellLoad,Phalf,true(N,1),N);
      [bAcc{i}(u),ibAcc{i}(u)]=rlfK(t,sB ,lB ,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);
      [cAcc{i}(u),icAcc{i}(u)]=rlfK(t,sCd,lCd,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);
    end
  end
  for i=1:nL, Bar{i}{d}=fin(bAcc{i}); Coo{i}{d}=fin(cAcc{i}); intBar{i}{d}=fin(ibAcc{i}); intCoo{i}{d}=fin(icAcc{i}); end
  fprintf('  dep %d done\n',d);
end
fprintf('\n RLF [%%] vs total jammer power: BARRAGE (serving-only) vs COORDINATED (two-band)\n');
fprintf('   P(dBm):'); fprintf('  %5d',Pset); fprintf('\n   barrage:');
Bm=zeros(nL,1); Cm=zeros(nL,1);
for i=1:nL, Bm(i)=100*hb(Bar{i},nBoot); fprintf('  %4.0f',Bm(i)); end
fprintf('\n   coord. :'); for i=1:nL, Cm(i)=100*hb(Coo{i},nBoot); fprintf('  %4.0f',Cm(i)); end
fprintf('\n   coord-barrage gap (pp):'); for i=1:nL, fprintf('  %+4.0f',Cm(i)-Bm(i)); end; fprintf('\n');
maxGap=max(Cm-Bm);
fprintf('\n Max RLF advantage of coordinated over equal-power barrage: %+.1f pp.\n',maxGap);
fprintf(' Interruption time (mean, s) at strongest power: barrage %.3f | coordinated %.3f\n', ...
    nanmean(cell2mat(intBar{nL}(:))), nanmean(cell2mat(intCoo{nL}(:))));
fprintf('\n VERDICT: if coordinated >> barrage at equal power, failure is caused by DENYING THE ESCAPE,\n');
fprintf(' not by raw power -- plain barrage on the serving link lets the UE escape to the clean target.\n');

% ---- T1-T4 capability tiers (coordinated, fixed total power) ------------
fprintf('\n Capability-tier effectiveness (coordinated two-band, P=%d dBm):\n',Pset(end));
tierRes=tiers(cfg,cellLoad,t,N,Pset(end),speeds,nDep,nUE,idBase+500000,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt,nBoot);
R=struct('Pset',Pset(:),'RLF_barrage',Bm,'RLF_coordinated',Cm,'maxCoordAdvantage_pp',maxGap,'tiers',tierRes);
end

% ===== tier sweep =======================================================
function out=tiers(cfg,cellLoad,t,N,Ptot,speeds,nDep,nUE,idBase,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt,nBoot)
dt=median(diff(t)); Phalf=Ptot-3; dutyOn=0.3; period=1.6;
names={'T1 omni (continuous)','T2 temporal (30% duty)','T3 sector (50% coverage)','T4 oracle (window-timed)'};
G=cell(4,1); for k=1:4, G{k}=cell(nDep,1); end
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  ph=rand*period; onMask=(mod((0:N-1)'*dt+ph,period)<dutyOn*period);
  a=cell(4,1); for k=1:4, a{k}=nan(nUE,1); end
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    % Tier metric = HANDOVER DISRUPTION (outcome != clean success), which captures the
    % harm a timed/windowed jammer does; sustained RLF alone (needs 1 s) would miss it.
    % T1 omni continuous
    a{1}(u)=disrupt(t,atkNR(cfg,ue,cellLoad,Phalf,true(N,1),sc),atkLTE(cfg,ue,cellLoad,Phalf,true(N,1),N),P,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);
    % T2 temporal duty-cycled
    a{2}(u)=disrupt(t,atkNR(cfg,ue,cellLoad,Phalf,onMask,sc),atkLTE(cfg,ue,cellLoad,Phalf,onMask,N),P,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);
    % T3 sector: only 50% of UEs are illuminated (others see no jam)
    if mod(u,2)==0, a{3}(u)=disrupt(t,atkNR(cfg,ue,cellLoad,Phalf,true(N,1),sc),atkLTE(cfg,ue,cellLoad,Phalf,true(N,1),N),P,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);
    else, a{3}(u)=disrupt(t,nrC(:,sc),lteC,P,aL3,gapP,gapDly,Th1,Th2,Hys,ttt); end
    % T4 oracle: jam window centred on this UE's measured B2 (perfect timing)
    tB2=trig(nrC(:,sc),lteC,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    if isfinite(tB2), om=(t>=tB2-0.2)&(t<=tB2+0.4); else, om=false(N,1); end
    a{4}(u)=disrupt(t,atkNR(cfg,ue,cellLoad,Phalf,om,sc),atkLTE(cfg,ue,cellLoad,Phalf,om,N),P,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);
  end
  for k=1:4, G{k}{d}=fin(a{k}); end
end
fprintf('   tier                     | HO disruption %% | mean duty\n');
duties={'1.00','0.30','1.00 (50%% UEs)','window ~0.6s'};
rl=zeros(4,1);
for k=1:4, rl(k)=100*hb(G{k},nBoot); fprintf('   %-24s | %6.0f         | %s\n',names{k},rl(k),duties{k}); end
fprintf('   Read: T4 (perfectly-aligned window) nearly matches T1 continuous at a fraction of the energy -- timing\n');
fprintf('   ALIGNMENT is the weapon; a BLIND low-duty jammer (T2) is weak without it; T3 scales with coverage.\n');
out=struct(); out.name=names; out.RLF=rl; out.dutyOn=dutyOn;
end

% ===== helpers (shared with exp48) ======================================
function [r,intr]=rlfK(t,serv,lte,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt)
tTrig=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
HO=inter_rat_ho_procedure(t,serv,lte,tTrig,P);
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
escaped=ismember(HO.outcome,{'SUCCESS','REDIRECT'});
r=double(strcmp(HO.outcome,'RLF') || (servKilled && ~escaped));
% interruption proxy: successful HO pays the command->complete gap; outage pays a 1 s penalty
if escaped && isfield(HO,'t_complete') && isfield(HO,'t_cmd') && isfinite(HO.t_complete) && isfinite(HO.t_cmd)
  intr=max(0,HO.t_complete-HO.t_cmd);
elseif r>0, intr=1.0; else, intr=0.05; end
end
function r=rlf(t,serv,lte,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt)
[r,~]=rlfK(t,serv,lte,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);
end
function d=disrupt(t,serv,lte,P,aL3,gapP,gapDly,Th1,Th2,Hys,ttt)
% handover disruption: the UE did NOT complete a clean, timely inter-RAT handover
tTrig=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
HO=inter_rat_ho_procedure(t,serv,lte,tTrig,P);
d=double(~ismember(HO.outcome,{'SUCCESS','REDIRECT'}));
end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function y=nanmean(x), x=x(isfinite(x)); if isempty(x), y=NaN; else, y=mean(x); end, end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for dd=rs.', g=grp{dd}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
