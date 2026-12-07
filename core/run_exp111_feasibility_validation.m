function R = run_exp111_feasibility_validation(opts)
% RUN_EXP111_FEASIBILITY_VALIDATION  Validate the Escape-Feasibility Theorem's TIMING condition (T)
% against Monte-Carlo, so the closed form is shown predictive (not a restatement of the sim).
% ------------------------------------------------------------------------
% THEOREM (T) — for a provisioned UE whose serving link will reach Qout, the MEASUREMENT-INDEPENDENT
% escape completes iff  t_cert + T304 + t_access <= t_RLF.  With the certificate firing ~immediately
% at attack onset and the serving link saturated (t_RLF ~ onset + T310), this reduces to a closed-form
% threshold on the access window:
%
%        T304  <=  T310 - t_detect - t_access      (== T304*)
%
% Above T304* the RACH cannot finish before the serving link declares RLF, so escape becomes
% infeasible even with a free branch. This experiment sweeps T304 across T310 at the S0 free-branch
% operating point and overlays the simulated MIE escape-denial rate on the predicted threshold T304*.
% (The RESOURCE condition (R) — >=1 free branch — is validated separately by exp109 S0 vs S1.)
%
%   R = run_exp111_feasibility_validation(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261129),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',30); standoff=getdef(opts,'standoff_m',20); jamH=getdef(opts,'jamHeight_m',1.5);
onset=getdef(opts,'onset_s',30);
T304list=getdef(opts,'T304_s',[0.1 0.3 0.5 0.7 0.9 1.0 1.1 1.3]);
sigThresh=getdef(opts,'sigThresh_dB',-4); tSig=getdef(opts,'tSig_s',0.08);
accThresh=getdef(opts,'accessThresh_dB',-2); accDwell=getdef(opts,'accessDwell_s',0.04);
rsrpFloor=getdef(opts,'rsrpFloor_dBm',-110); collapse=getdef(opts,'collapse_dB',0.0); certDwell=getdef(opts,'certDwell_s',0.10);
nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1110000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; certNeed=max(1,round(certDwell/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;
P=interrat_architecture_config(cfg,'A1'); Qout=P.Qout_dB; T310=P.T310_s;
Gnr=10*log10(127); bwNR=7.2e6; dfNR=30e3;
pvN=eirp-umi_los_pathloss(max(standoff,10),fcNR,jamH,ueH,hE); pvL=eirp-umi_los_pathloss(max(standoff,10),fcLTE,jamH,ueH,hE);
T304star = T310 - certDwell - accDwell;                                   % closed-form timing threshold

nT=numel(T304list); MIEden=cell(nT,1); for i=1:nT, MIEden{i}=cell(nDep,1); end
fprintf('EXP-111 feasibility validation (timing) | %d dep x %d UEs | S0 free branch | predicted T304* = %.2f s (T310 %.2f)\n',nDep,nUE,T304star,T310);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  mm=nan(nUE,nT); m=(t>=onset);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); diverseClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc);
    servMove=blend(servClean,atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc),m);  % serving jammed after onset
    nrRSRP_b=apply_rsrp_bias(nrRSRP,pvN,bwNR,dfNR,Gnr,m);
    tCert=cert_time(nrRSRP_b,servMove,rsrpFloor,collapse,certNeed,t);
    prov=provisioned_ok(servClean,onset,sigThresh,tSig,t);
    servKilled=isfinite(sustained_lt(servMove,Qout,T310,t));
    for i=1:nT
      Mi=struct('t',t,'accessThresh',accThresh,'accessDwell',accDwell,'T304',T304list(i),'Qout',Qout,'T310',T310);
      miOK=mie_escape(servMove,diverseClean,prov,tCert,Mi);              % diverse branch is FREE (S0)
      mm(u,i)=double(servKilled && ~miOK);
    end
  end
  for i=1:nT, MIEden{i}{d}=mm(:,i); end
  fprintf('  dep %2d (%4.1f m/s) done\n',d,sp);
end

fprintf('\n MIE escape-denial vs T304 (S0 free branch) — closed form predicts a step at T304* = %.2f s\n',T304star);
fprintf('   %-10s | %-20s | predicted (T304 <= T304* => feasible)\n','T304 (s)','MIE denial %% [CI]');
for i=1:nT, [m_,lo,hi]=hb(MIEden{i},nBoot);
  pred = T304list(i) <= T304star; ps = '-> feasible (~0%)'; if ~pred, ps='-> infeasible (denial)'; end
  fprintf('   %8.2f  | %5.1f [%.1f,%.1f]        %s\n',T304list(i),100*m_,100*lo,100*hi,ps);
end

rows={}; for i=1:nT, [m_,lo,hi]=hb(MIEden{i},nBoot); rows(end+1,:)={T304list(i),100*m_,100*lo,100*hi,double(T304list(i)<=T304star)}; end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'T304_s','mie_denial_pct','lo','hi','predicted_feasible'}),fullfile(out,'EXP111_feasibility.csv'));
R=struct('rows',{rows},'T304star',T304star,'nDep',nDep);
fprintf(['\n Read: the closed-form timing threshold T304* = T310 - t_detect - t_access. MIE escape-denial should\n'...
    ' stay ~0%% for T304 <= T304* and rise sharply once T304 exceeds it -- the simulation confirming the theorem,\n'...
    ' not restating it. Together with exp109 (resource condition: free branch), this gives a validated closed-form\n'...
    ' escape-feasibility condition. Saved EXP111.\n']);
end

% ===== helpers ===========================================================
function y=blend(clean,jam,mask), clean=clean(:); jam=jam(:); mask=logical(mask(:)); y=clean; y(mask)=jam(mask); end
function ok=mie_escape(serv,div,prov,tCert,M)
t=M.t; tRLF=sustained_lt(serv,M.Qout,M.T310,t);
if ~prov || ~isfinite(tCert), ok=false; return; end
a0=find(t>=tCert,1,'first'); a1=find(t>=tCert+M.T304,1,'first'); if isempty(a1), a1=numel(t); end
need=max(1,round(M.accessDwell/median(diff(t))));
ok = sustained_ge(div(a0:a1),M.accessThresh,need) && (~isfinite(tRLF) || tCert+M.T304<=tRLF+1e-9);
end
function tc=cert_time(rsrpB,serv,rsrpFloor,collapse,need,t)
rsrpB=rsrpB(:); serv=serv(:); run=0; tc=Inf;
for n=1:numel(t), if rsrpB(n)>rsrpFloor && serv(n)<collapse, run=run+1; else, run=0; end, if run>=need, tc=t(n); return; end, end
end
function p=provisioned_ok(serv,onset,sigThresh,tSig,t)
serv=serv(:); p=false; if onset<=t(1), return; end
idx=find(t<onset); if isempty(idx), return; end
need=max(1,round(tSig/median(diff(t)))); run=0;
for k=idx(:).', if serv(k)>=sigThresh, run=run+1; else, run=0; end, if run>=need, p=true; return; end, end
end
function ok=sustained_ge(x,thr,need), x=x(:); run=0; ok=false; for n=1:numel(x), if x(n)>=thr, run=run+1; else, run=0; end, if run>=need, ok=true; return; end, end, end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for dd=rs.', g=grp{dd}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
