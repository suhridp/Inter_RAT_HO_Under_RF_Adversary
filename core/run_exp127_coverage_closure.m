function R = run_exp127_coverage_closure(opts)
%RUN_EXP127_COVERAGE_CLOSURE  Close the five temporal-x-geometry coverage gaps in ONE file.
% Each sub-study is a minimal graft onto the engine of its parent experiment (helper calls copied
% verbatim), is wrapped in try/catch, and writes its own CSV. One sub-study failing does not stop
% the rest. SMOKE-TEST FIRST:  run_exp127_coverage_closure(struct('quick',true))  (nDep=2).
%
%   S1  Poisoning (temporal type C) x geometry {static,roaming,tracking}   [gap 1]  (parent: exp122+exp124)
%   S2  Ping-pong x geometry x temporal-period sweep                        [gap 2]  (parent: exp107)
%   S3  Delayed LTE->NR RETURN under a temporal NR-jam                      [gap 3]  (parent: exp106 logic, return direction)
%   S4  Temporal burst-duration (instantaneous->sustained) x speed         [gap 4]  (parent: exp124)
%   S5  exp72 (escape stages) + exp48 (RLF 2x2) executed and saved          [gap 5]  (calls the existing drivers)
%
%   run_exp127_coverage_closure()                         % all, nDep=24 (S1/S2 nDep=12)
%   run_exp127_coverage_closure(struct('quick',true))     % smoke test, nDep=2
%   run_exp127_coverage_closure(struct('only',{{'S1','S3'}}))  % subset
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
quick=getdef(opts,'quick',false);
only=getdef(opts,'only',{}); if ischar(only)||isstring(only), only=cellstr(only); end
want=@(tag) isempty(only)||any(strcmp(only,tag));
root=fileparts(mfilename('fullpath')); art=fullfile(fileparts(root),'artifacts'); if ~exist(art,'dir'), mkdir(art); end
R=struct();
fprintf('\n===== EXP-127 COVERAGE CLOSURE (temporal x geometry gap-filling)%s =====\n', tern(quick,' [QUICK]',''));

if want('S1'), try, R.S1=s1_poisoning_geometry(opts,art,quick); catch E, fprintf(2,'[S1] FAILED: %s\n',E.message); end, end
if want('S2'), try, R.S2=s2_pingpong_geometry_period(opts,art,quick); catch E, fprintf(2,'[S2] FAILED: %s\n',E.message); end, end
if want('S3'), try, R.S3=s3_return_delay(opts,art,quick); catch E, fprintf(2,'[S3] FAILED: %s\n',E.message); end, end
if want('S4'), try, R.S4=s4_burst_speed(opts,art,quick); catch E, fprintf(2,'[S4] FAILED: %s\n',E.message); end, end
if want('S5'), try, nD=getdef(opts,'nDep', tern(quick,2,24));
    fprintf('\n[S5] running exp72 (escape stages) + exp48 (RLF 2x2) at nDep=%d ...\n',nD);
    run_exp72_escape_stages(struct('nDep',nD)); run_exp48_rlf_2x2(struct('nDep',nD));
    fprintf('[S5] exp72 + exp48 executed and saved.\n');
  catch E, fprintf(2,'[S5] FAILED: %s\n',E.message); end, end
fprintf('\n===== EXP-127 done. New CSVs: EXP127_poisoning_by_geometry / _pingpong_geometry_period / _return_delay / _burst_speed =====\n');
end

% ======================================================================
% S1 -- Poisoning (C) x geometry  (exp122 poisoning engine + exp124 geometry gain)
% ======================================================================
function out=s1_poisoning_geometry(opts,art,quick)
rng(getdef(opts,'rngSeed',20261203)+1,'twister');
mp=getdef(opts,'modelPath',fullfile(art,'event_predictor_lstm_K10.mat'));
if ~exist(mp,'file'), fprintf(2,'[S1] LSTM model not found (%s); skipping. Run exp118/train first.\n',mp); out=[]; return; end
S=load(mp); model=S.model; gate=getdef(opts,'predGate',0.5); H=model.H; muN=model.normalization.mu(:); sgN=model.normalization.sg(:);
cfg=config_expo1(); cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
cfg.nr.referenceSignal.rsAllocationFraction=0.10; cfg.lte.referenceSignal.rsAllocationFraction=0.10;
nDep=getdef(opts,'nDep', tern(quick,2,12)); nUE=getdef(opts,'nUEPerDep', tern(quick,4,12));
speeds=[5 7.5 10 12.5 15 17.5 20];
eirp=getdef(opts,'eirp_dBm',45); jamH=1.5; stand=20; Pref=-50; jamSpeed=15;
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006;
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;
Dlist=[0.08 0.16 0.24 0.32 0.40 0.56 0.72 1.00]; nD=numel(Dlist);
modes=["static" "roaming" "tracking"];
fprintf('\n[S1] POISONING (C) x GEOMETRY | %d dep x %d UE | static/roaming/tracking\n',nDep,nUE);
rows={};
for mi=1:numel(modes), mode=modes(mi);
  Dp=cell(nDep,1);
  for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=1270000+10000*mi+1000*d;
    jamM=w2_jammer_trajectory(cfg,off,struct('speed_mps',jamSpeed,'height_m',jamH));
    AX=zeros(nUE,1); AY=zeros(nUE,1);
    for u=1:nUE, tr=w2_forward_trajectory(cfg,off+u,struct('speed_mps',sp)); AX(u)=tr.position_m(1,1); AY(u)=tr.position_m(1,2); end
    jpS=[median(AX) median(AY)];
    dp=nan(nUE,1);
    for u=1:nUE, uid=off+u;
      ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      servClean=nrC(:,sc); nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
      nrSc=l3_filter(servClean,aL3); lteSc=gapfilt(lteC,t,gapP,gapDly,aL3gap);
      servPeak=atkNR(cfg,ue,cellLoad,Pref,true(N,1),sc);
      switch mode
        case "static",   jp=jpS;
        case "roaming",  jp=jamM.position_m;
        case "tracking", jp=ue.position_m + stand*[1 0];
      end
      g=10.^((jammer_rx_power(eirp,jp,ue.position_m,fcNR,jamH,ueH,hE)-Pref)/10);
      servJam=apply_moving_jammer(servClean,servPeak,g);                 % geometry-aware jammed serving
      tNatB2=firstrun((nrSc+Hys<Th1)&(lteSc-Hys>Th2),needT,t);
      cand=find(t>=0.5 & t<=t(end)-1.5 & servClean>Th1+3 & lteC>Th2);
      if isempty(cand), continue; end
      if isfinite(tNatB2), cand=cand(t(cand)<tNatB2-1.5); end
      if isempty(cand), continue; end
      [~,ci]=max(servClean(cand)); i0=cand(ci); t0=t(i0);
      cP=Inf;
      for k=1:nD, D=Dlist(k); win=(t>=t0)&(t<=t0+D);
        servA=servClean; servA(win)=servJam(win); nrSa=l3_filter(servA,aL3);
        Smat=[nrRSRP,lteRSRP,nrSa,lteSc];
        [p,tend]=cho_predict(model,Smat,H,muN,sgN,t);
        tpc=tend(find((p(:)>gate)&(tend(:)>=t0),1,'first'));
        if ~isempty(tpc)&&tpc<=t0+D, cP=min(cP,D); end
      end
      dp(u)=cP;
    end
    Dp{d}=dp(~isnan(dp));
  end
  allD=cell2mat(cellfun(@(x)x(:),Dp,'uni',0)); feas=100*mean(isfinite(allD)); mD=med(allD(isfinite(allD)));
  fprintf('   %-8s | pred-CHO poisoning feasible %5.1f%% | Dmin median %s s\n',mode,feas,numstr(mD));
  rows(end+1,:)={char(mode),feas,mD}; %#ok<AGROW>
end
writetable(cell2table(rows,'VariableNames',{'geometry','poison_feasible_pct','Dmin_median_s'}),fullfile(art,'EXP127_poisoning_by_geometry.csv'));
out=struct('rows',{rows});
fprintf(' [S1] Saved EXP127_poisoning_by_geometry.csv (expect tracking feasible; static/roaming lower -> poisoning needs close range)\n');
end

% ======================================================================
% S2 -- Ping-pong x geometry x temporal-period  (exp107 engine + footprint gating)
% ======================================================================
function out=s2_pingpong_geometry_period(opts,art,quick)
rng(getdef(opts,'rngSeed',20261203)+2,'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
cfg.nr.referenceSignal.rsAllocationFraction=0.10; cfg.lte.referenceSignal.rsAllocationFraction=0.10;
nDep=getdef(opts,'nDep', tern(quick,2,24)); nUE=getdef(opts,'nUEPerDep', tern(quick,5,20));
speeds=[5 7.5 10 12.5 15 17.5 20];
eirp=30; stand=20; jamH=1.5; Pref=-50; jamSpeed=15;
t=cfg.simTime.timeVector(:); N=numel(t); nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;
pvN=eirp-umi_los_pathloss(max(stand,10),fcNR,jamH,ueH,hE); pvL=eirp-umi_los_pathloss(max(stand,10),fcLTE,jamH,ueH,hE);
Mbase=mobility_frozen_config(cfg,struct('triggerQuantity','SINR')); Mbase.t=t;
modes=["static" "roaming" "tracking"]; pds=getdef(opts,'phase_list_s',[0.8 1.6 3.2]);
gThr=getdef(opts,'footGainThresh',1.0);
fprintf('\n[S2] PING-PONG x GEOMETRY x PERIOD | %d dep x %d UE | periods %s s\n',nDep,nUE,num2str(pds));
rows={};
for mi=1:numel(modes), mode=modes(mi);
  for pi=1:numel(pds), pd=pds(pi); cyc=2*pd;
    PPe=cell(nDep,1);
    for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=1271000+10000*mi+1000*pi+d;
      jamM=w2_jammer_trajectory(cfg,off,struct('speed_mps',jamSpeed,'height_m',jamH));
      AX=zeros(nUE,1); AY=zeros(nUE,1);
      for u=1:nUE, tr=w2_edge_roam_trajectory(cfg,off+u,struct('speed_mps',sp)); AX(u)=tr.position_m(1,1); AY(u)=tr.position_m(1,2); end
      jpS=[median(AX) median(AY)];
      ee=nan(nUE,1);
      for u=1:nUE, uid=off+u; ph=rand*cyc;
        mkNR=(mod(t-ph,cyc)<pd); mkLTE=~mkNR;
        ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
        [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
        switch mode
          case "static",   jp=jpS;
          case "roaming",  jp=jamM.position_m;
          case "tracking", jp=ue.position_m + stand*[1 0];
        end
        g=10.^((jammer_rx_power(eirp,jp,ue.position_m,fcNR,jamH,ueH,hE)-Pref)/10);
        inFoot=g(:)>=gThr;                                               % UE inside the emitter footprint
        mkNRg=mkNR(:)&inFoot; mkLTEg=mkLTE(:)&inFoot;
        [~,nrAtk,~]=w2_all_sinr_relevel(cfg,ue,cellLoad,pvN,-Inf,-Inf,mkNRg);
        lteJ=atkLTE(cfg,ue,cellLoad,pvL,mkLTEg,N);
        Mc=Mbase; Mc.servCellId=sc; Mc.returnEvent='B2'; Mc.MTS=1.0;
        rA=mobility_cycle_count_v5(nrAtk,lteJ,nrAtk,lteJ,Mc);
        ee(u)=rA.pingpongInter;
      end
      PPe{d}=ee;
    end
    [me,le,he]=hbcell(PPe);
    fprintf('   %-8s period %.1f s | inter-RAT ping-pong %5.2f [%.2f,%.2f] cyc/UE\n',mode,pd,me,le,he);
    rows(end+1,:)={char(mode),pd,me,le,he}; %#ok<AGROW>
  end
end
writetable(cell2table(rows,'VariableNames',{'geometry','period_s','inter_cyc','inter_lo','inter_hi'}),fullfile(art,'EXP127_pingpong_geometry_period.csv'));
out=struct('rows',{rows});
fprintf(' [S2] Saved EXP127_pingpong_geometry_period.csv (tracking strongest; static/roaming reduced by intermittent footprint)\n');
end

% ======================================================================
% S3 -- Delayed LTE->NR return  (return direction; NR jammed during recovery)
% ======================================================================
function out=s3_return_delay(opts,art,quick)
rng(getdef(opts,'rngSeed',20261203)+3,'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
cfg.nr.referenceSignal.rsAllocationFraction=0.10; cfg.lte.referenceSignal.rsAllocationFraction=0.10;
nDep=getdef(opts,'nDep', tern(quick,2,24)); nUE=getdef(opts,'nUEPerDep', tern(quick,5,20));
speeds=[5 7.5 10 12.5 15 17.5 20];
eirp=30; stand=20; jamH=1.5; aL3=0.1294;
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
retTh=getdef(opts,'returnTh_dB',Th1+2);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;
pvN=eirp-umi_los_pathloss(max(stand,10),fcNR,jamH,ueH,hE);
fprintf('\n[S3] DELAYED LTE->NR RETURN (tracker jams NR during recovery) | %d dep x %d UE\n',nDep,nUE);
DB=cell(nDep,1); NBc=cell(nDep,1);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=1272000+1000*d;
  db=nan(nUE,1); nb=nan(nUE,1);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,~]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); nrSc=l3_filter(servClean,aL3);
    tRetC=sustainedAbove(nrSc,retTh,needT,t);                            % NR recovers (return-eligible), clean
    if ~isfinite(tRetC), continue; end
    win=(t>=tRetC); servJ=atkNR(cfg,ue,cellLoad,pvN,win,sc); nrSj=l3_filter(servJ,aL3);
    tRetJ=sustainedAbove(nrSj,retTh,needT,t);                           % return under NR-jam
    if isfinite(tRetJ), db(u)=1000*max(0,tRetJ-tRetC); nb(u)=0; else, nb(u)=1; end
  end
  DB{d}=db(isfinite(db)); NBc{d}=nb(isfinite(nb));
end
medD=medfin(DB); [mn,~,~]=hbcell(NBc);
fprintf('   return delay median %.0f ms | never-return %4.1f%%\n',medD,100*mn);
writetable(table(medD,100*mn,'VariableNames',{'return_delay_median_ms','never_return_pct'}),fullfile(art,'EXP127_return_delay.csv'));
out=struct('return_delay_ms',medD,'never_pct',100*mn);
fprintf(' [S3] Saved EXP127_return_delay.csv\n');
end

% ======================================================================
% S4 -- Temporal burst-duration x speed  (exp124 outage screen, static geom, burst swept)
% ======================================================================
function out=s4_burst_speed(opts,art,quick)
rng(getdef(opts,'rngSeed',20261203)+4,'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=1;
cfg.nr.referenceSignal.rsAllocationFraction=0.10; cfg.lte.referenceSignal.rsAllocationFraction=0.10;
nDep=getdef(opts,'nDep', tern(quick,2,24)); nUE=getdef(opts,'nUEPerDep', tern(quick,20,100));
speeds=getdef(opts,'speeds_mps',[5 10 15 20]);
eirp=45; jamH=1.5; Pref=-50; Qout=-8;
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s;
step=max(1,round(1.0/dt)); ti=1:step:N; epHold=max(1,round(1.0/(step*dt)));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;
bursts=getdef(opts,'burst_s',[0.2 0.5 1.0 2.0 Inf]);                    % Inf = sustained
fprintf('\n[S4] TEMPORAL BURST x SPEED (static geom) | %d dep x %d UE | bursts %s (Inf=sustained)\n',nDep,nUE,num2str(bursts));
rows={};
for bi=1:numel(bursts), Dur=bursts(bi);
  for si=1:numel(speeds), sp=speeds(si);
    OUT=cell(nDep,1); CLN=cell(nDep,1);
    for d=1:nDep, off=1273000+10000*bi+1000*si+d;
      AX=zeros(nUE,1); AY=zeros(nUE,1);
      for u=1:nUE, tr=w2_edge_roam_trajectory(cfg,off+u,struct('speed_mps',sp)); AX(u)=tr.position_m(1,1); AY(u)=tr.position_m(1,2); end
      jpS=[median(AX) median(AY)];
      outU=false(nUE,1); clnU=false(nUE,1);
      for u=1:nUE, uid=off+u;
        ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
        [nrC,~,~]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
        servClean=nrC(:,sc); servPeak=atkNR(cfg,ue,cellLoad,Pref,true(N,1),sc);
        g=10.^((jammer_rx_power(eirp,jpS,ue.position_m,fcNR,jamH,ueH,hE)-Pref)/10);
        if isfinite(Dur), t0=t(round(N/2)); win=(t>=t0)&(t<=t0+Dur); else, win=true(N,1); end
        gw=g(:).*double(win(:));                                        % jam only during the burst
        servJ=apply_moving_jammer(servClean,servPeak,gw);
        sJ=servJ(ti); sC=servClean(ti);
        outU(u)=runlen(sJ<Qout)>=epHold; clnU(u)=runlen(sC<Qout)>=epHold;
      end
      OUT{d}=outU; CLN{d}=clnU;
    end
    [dm,dl,dh]=clRateDiff(OUT,CLN);
    dlabel=tern(isfinite(Dur),sprintf('%.1f',Dur),'sust');
    fprintf('   burst %-4s s speed %2d | attack margin %5.1f [%.1f,%.1f] pp\n',dlabel,sp,100*dm,100*dl,100*dh);
    rows(end+1,:)={Dur,sp,100*dm,100*dl,100*dh}; %#ok<AGROW>
  end
end
writetable(cell2table(rows,'VariableNames',{'burst_s','speed_mps','margin_pct','margin_lo','margin_hi'}),fullfile(art,'EXP127_burst_speed.csv'));
out=struct('rows',{rows});
fprintf(' [S4] Saved EXP127_burst_speed.csv (instantaneous->sustained temporal type crossed with speed)\n');
end

% ===== shared helpers (copied verbatim from exp122/124/107/106) ==========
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
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function tt=firstrun(c,need,t), c=c(:); run=0; tt=Inf; for n=1:numel(c), if c(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end, end
function tt=sustainedAbove(x,thr,need,t), x=x(:); c=(x>thr); run=0; tt=Inf; for n=1:numel(c), if c(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end, end
function L=runlen(b), b=b(:).'; L=0; c=0; for i=1:numel(b), if b(i), c=c+1; if c>L, L=c; end, else, c=0; end, end, end
function m=med(x), x=x(~isnan(x)); if isempty(x), m=NaN; else, m=median(x); end, end
function md=medfin(grp), v=cell2mat(cellfun(@(x)x(:),grp(:),'uni',0)); v=v(isfinite(v)); if isempty(v), md=NaN; else, md=median(v); end, end
function s=numstr(x), if isnan(x)||~isfinite(x), s='inf'; else, s=sprintf('%.2f',x); end, end
function [m,lo,hi]=clRateDiff(grpA,grpB)                                  % paired per-UE margin, cluster-bootstrap
nBoot=2000; grpA=grpA(:); grpB=grpB(:); D=numel(grpA);
va=[]; vb=[]; for d=1:D, va=[va; grpA{d}(:)]; vb=[vb; grpB{d}(:)]; end; m=mean(va)-mean(vb); %#ok<AGROW>
bs=nan(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); xa=[]; xb=[]; for d=rs.', xa=[xa; grpA{d}(:)]; xb=[xb; grpB{d}(:)]; end %#ok<AGROW>
  if ~isempty(xa), bs(b)=mean(xa)-mean(xb); end, end
q=quantile(bs(~isnan(bs)),[.025 .975]); lo=q(1); hi=q(2);
end
function [m,lo,hi]=hbcell(grp)                                            % pooled mean + cluster-bootstrap CI
nBoot=2000; grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp);
pooled=cell2mat(grp); if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for dd=rs.', g=grp{dd}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function y=tern(c,a,b), if c, y=a; else, y=b; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
