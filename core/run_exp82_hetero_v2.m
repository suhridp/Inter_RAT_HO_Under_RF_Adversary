function R = run_exp82_hetero_v2(opts)
% RUN_EXP82_HETERO_V2  Heterogeneous-UE robustness of the three measurement-layer
% v2 defences (CID / generalized escape set / FDT). The earlier validations used
% fairly uniform UE configs; a reviewer may ask whether the results are a
% synchronization artifact. Here every UE draws an INDEPENDENT speed (wide range)
% and a random trajectory inset, under ONE global attacker schedule shared by all
% UEs. If the three results hold, they are not an artifact of synchronized UEs.
%   R = run_exp82_hetero_v2(struct('nDep',12,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261125),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',12); nUE=getdef(opts,'nUEPerDep',25);
vlo=getdef(opts,'speedLo',5); vhi=getdef(opts,'speedHi',25);     % wide per-UE speed range
jam=getdef(opts,'tgtJam_dBm',-45); congDrop=getdef(opts,'congDrop_dB',25); jamDrop=getdef(opts,'jamDrop_dB',40);
Kset=getdef(opts,'K',4); Mset=getdef(opts,'nSubBands',6); fdtBW=getdef(opts,'fdtBW_MHz',5);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006;
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t));
cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); Qout=P.Qout_dB; T310=P.T310_s;
pSel=struct('accessSINR',0,'accessDwell',0.05,'Qout',Qout,'T310',T310,'cmdLead',0.03,'T304',0.2);
dp=struct('healthyRSRP_dBm',getdef(opts,'healthyRSRP_dBm',-67),'collapseSINR_dB',3,'fracThresh',0.5,'winSec',0.32);
dutyOn=0.5; period=1.6;
detJ=zeros(nDep,1); faC=zeros(nDep,1); rlfOne=[]; rlfAll=[]; fdtAvail=[];
fprintf('EXP-82 heterogeneous-UE robustness of v2 defences | %d dep x %d UEs | speed U[%g,%g] m/s, one global schedule\n',nDep,nUE,vlo,vhi);
for d=1:nDep, off=820000+1000*d;
  ph=rand*period; gon=(mod((0:N-1)'*dt+ph,period)<dutyOn*period);
  Rj=nan(N,nUE); Sj=nan(N,nUE); Rc=nan(N,nUE); Sc=nan(N,nUE); ro=nan(nUE,1); ra=nan(nUE,1); fa=nan(nUE,1);
  for u=1:nUE, uid=off+u;
    sp=vlo+(vhi-vlo)*rand;                         % INDEPENDENT per-UE speed
    inset=50+300*rand;                              % random trajectory inset
    tr=w2_forward_trajectory(cfg,uid,struct('speed_mps',sp,'startInset_m',inset));
    ue=w2_build_multicell_env(cfg,tr,uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    % CID: global jam vs independent congestion
    Rj(:,u)=lteRSRP; Sj(:,u)=atkLTE(cfg,ue,cellLoad,jam,gon,N);
    cph=rand*period; con=(mod((0:N-1)'*dt+cph,period)<dutyOn*period);
    Rc(:,u)=lteRSRP; Sc(:,u)=lteC-congDrop*double(con);
    % escape set: one clean vs all jammed
    tTrig=trig(servClean,lteC,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    cand=zeros(N,Kset); cand(:,1)=lteC;
    for k=2:Kset
      ue2=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid+100000*k,struct('speed_mps',sp,'startInset_m',inset)),uid+100000*k);
      [~,~,lteK]=w2_all_sinr_relevel(cfg,ue2,cellLoad,-Inf,-Inf,-Inf); cand(:,k)=lteK;
    end
    cOne=cand; cOne(:,1:Kset-1)=cOne(:,1:Kset-1)-jamDrop; cAll=cand-jamDrop;
    ro(u)=double(strcmp(multi_escape_select(servClean,cOne,tTrig,t,pSel),'RLF'));
    ra(u)=double(strcmp(multi_escape_select(servClean,cAll,tTrig,t,pSel),'RLF'));
    % FDT: narrow jam, M sub-bands -> escape should stay viable
    [~,sc2]=freqdiv_trigger(cfg,ue,jam,fdtBW*1e6,true(N,1),Mset);
    fa(u)=double(isfinite(sust_ge(sc2,Th2,ttt,t)));
  end
  oj=coordinated_jam_detect(Rj,Sj,t,dp); oc=coordinated_jam_detect(Rc,Sc,t,dp);
  detJ(d)=oj.detected; faC(d)=oc.detected;
  rlfOne=[rlfOne; mean(fin(ro))]; rlfAll=[rlfAll; mean(fin(ra))]; fdtAvail=[fdtAvail; mean(fin(fa))]; %#ok<AGROW>
  fprintf('  dep %2d done\n',d);
end
R=struct('cidDet',mean(detJ),'cidFA',mean(faC),'escapeRLF_oneClean',mean(rlfOne), ...
         'escapeRLF_allJam',mean(rlfAll),'fdtAvail',mean(fdtAvail));
fprintf('\n Heterogeneous-UE results (one global schedule, per-UE speed/inset varied):\n');
fprintf('   CID  : detection %.0f%% | congestion false-alarm %.0f%%  (expect ~100 / ~0)\n',100*R.cidDet,100*R.cidFA);
fprintf('   ESC  : RLF one-clean %.1f%% | all-jammed %.1f%%          (expect ~0 / ~60)\n',100*R.escapeRLF_oneClean,100*R.escapeRLF_allJam);
fprintf('   FDT  : escape available %.0f%% at %g MHz jam, M=%d       (expect ~100)\n',100*R.fdtAvail,fdtBW,Mset);
fprintf(' Read: if these match the uniform-UE validations, the v2 defences are robust to UE\n');
fprintf(' heterogeneity -- not a synchronization artifact.\n');
end

% ---- verified shared helpers -------------------------------------------
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function tt=sust_ge(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)>=thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
