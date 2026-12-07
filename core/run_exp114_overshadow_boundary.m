function R = run_exp114_overshadow_boundary(opts)
% RUN_EXP114_OVERSHADOW_BOUNDARY  The honest validity limit: a STRONGER (overshadowing/rogue-cell)
% adversary that CAN manipulate RSRP, unlike the blind interference jammer.
% ------------------------------------------------------------------------
% The interference jammer cannot lower RSRP (keystone, §7) -> RTI is provably immune and the MIE
% certificate (RSRP-healthy AND SINR-collapsed) is unforgeable. An OVERSHADOWING attacker transmits a
% coherent cell-replica (PSS/SSS/PBCH) and CAN pull the measured RSRP DOWN by dRSRP_os dB. This is a
% different, stronger, EXPENSIVE and DETECTABLE threat (a fake base station), not the cheap blind
% emitter -- but it is the honest boundary. We sweep the overshadowing capability dRSRP_os and show:
%   (i) RSRP-B2 premature immunity BREAKS (lowering serving RSRP fires the B2 early);
%   (ii) the certificate becomes EVADABLE (pulling RSRP below the healthy floor suppresses it).
% At dRSRP_os = 0 (the blind interference adversary) premature = 0 and certificate = 100% -- our
% defence holds; it degrades only for the stronger adversary, which is itself detectable (an RSRP
% inconsistent with geometry/TA). This bounds RTI/MIE to the interference-adversary class.
%
%   R = run_exp114_overshadow_boundary(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261129),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',30); standoff=getdef(opts,'standoff_m',20); jamH=getdef(opts,'jamHeight_m',1.5);
onset=getdef(opts,'onset_s',30);
dRSRP=getdef(opts,'dRSRP_os_dB',[0 3 6 10 15 20 25 30]);               % overshadowing RSRP pull-down capability
margin=getdef(opts,'premMargin_s',0.2);
rsrpFloor=getdef(opts,'rsrpFloor_dBm',-110); dropThr=getdef(opts,'certDrop_dB',12); baseWin=getdef(opts,'certBaseline_s',2.0); dwell=getdef(opts,'fireDwell_s',0.10);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1140000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt)); dwN=max(1,round(dwell/dt)); baseN=max(1,round(baseWin/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;
Gnr=10*log10(127); bwNR=7.2e6; dfNR=30e3;
pvN=eirp-umi_los_pathloss(max(standoff,10),fcNR,jamH,ueH,hE);
nD=numel(dRSRP); PREM=cell(nD,1); CERT=cell(nD,1); for i=1:nD, PREM{i}=cell(nDep,1); CERT{i}=cell(nDep,1); end

fprintf('EXP-114 overshadowing boundary | %d dep x %d UEs | tracker P_v %.1f dBm | dRSRP_os sweep (dB): %s\n',nDep,nUE,pvN,num2str(dRSRP));
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  pm=nan(nUE,nD); cf=nan(nUE,nD); m=(t>=onset);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc);
    servMove=blend(servClean,atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc),m);
    rsrp_inflate=apply_rsrp_bias(nrRSRP,pvN,bwNR,dfNR,Gnr,m);          % interference inflation (keystone, +only)
    gnC=gapn(lteClean,t,gapP,gapDly,aL3gap); avC=avn(lteClean,t,gapP,gapDly);
    tClean=b2fire(l3_filter(servClean,aL3),gnC,Th1,Th2,Hys,avC,needT,t);
    fsR0=l3_filter(nrRSRP,aL3);
    if isfinite(tClean), ix=find(t>=tClean,1); Th1r=fsR0(ix)+Hys+1e-6; else, Th1r=NaN; end
    for i=1:nD
      rsrp_os = rsrp_inflate - dRSRP(i)*double(m);                    % overshadowing pulls RSRP DOWN
      % (i) RSRP-B2 premature: lowered serving RSRP can fire B2 early
      if isfinite(tClean)
        tB2   =b2fire(l3_filter(rsrp_os,aL3),gnC,Th1r,Th2,Hys,avC,needT,t);
        tB2_na=b2fire(fsR0,             gnC,Th1r,Th2,Hys,avC,needT,t);  % no-attack reference
        pm(u,i)=prem(tB2,tB2_na,margin,servClean,t);
      else, pm(u,i)=0; end
      % (ii) certificate evadability: RSRP-healthy clause uses the (possibly lowered) RSRP
      cf(u,i)=double(isfinite(anom_cert(servMove,rsrp_os,baseN,dropThr,rsrpFloor,dwN,t)));
    end
  end
  for i=1:nD, PREM{i}{d}=pm(:,i); CERT{i}{d}=cf(:,i); end
  fprintf('  dep %2d (%4.1f m/s) done\n',d,sp);
end

fprintf('\n OVERSHADOWING BOUNDARY (cluster 95%% CI; tracker P_v %.1f dBm)\n',pvN);
fprintf('   %-14s | %-22s | %-22s\n','dRSRP_os (dB)','RSRP-B2 premature %','certificate fire %');
for i=1:nD, [mp,lp,hp]=hb(PREM{i},nBoot); [mc,lc,hc]=hb(CERT{i},nBoot);
  tagp=''; if dRSRP(i)==0, tagp=' <- blind interference adversary (our defence holds)'; end
  fprintf('   %10d    | %5.1f [%.1f,%.1f]         | %5.1f [%.1f,%.1f]%s\n',dRSRP(i),100*mp,100*lp,100*hp,100*mc,100*lc,100*hc,tagp);
end

rows={}; for i=1:nD, [mp,~,~]=hb(PREM{i},nBoot); [mc,~,~]=hb(CERT{i},nBoot); rows(end+1,:)={dRSRP(i),100*mp,100*mc}; end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'dRSRP_os_dB','rsrp_premature_pct','cert_fire_pct'}),fullfile(out,'EXP114_overshadow.csv'));
R=struct('rows',{rows},'nDep',nDep);
fprintf(['\n Read: at dRSRP_os = 0 (blind interference adversary) premature = ~0%% and certificate = ~100%% --\n'...
    ' RTI and MIE hold. As an OVERSHADOWING adversary pulls RSRP down, premature rises (immunity breaks) and\n'...
    ' the certificate fire-rate falls (evadable). This is the honest validity boundary: RTI/MIE are proven for\n'...
    ' the interference-adversary class; the RSRP-manipulating adversary is a stronger, detectable (rogue-cell)\n'...
    ' threat tied to the separate reference-signal-authentication problem. Saved EXP114.\n']);
end

% ===== helpers ===========================================================
function y=blend(c,j,m), c=c(:); j=j(:); m=logical(m(:)); y=c; y(m)=j(m); end
function p=prem(tTrig,tRef,margin,serv,t)
if isfinite(tTrig)&&isfinite(tRef)&&tTrig<tRef-margin, ix=find(t>=tTrig,1); p=double(serv(ix)>0); else, p=0; end
end
function tc=anom_cert(serv,rsrp,baseN,dropThr,rsrpFloor,need,t)
serv=serv(:); rsrp=rsrp(:); run=0; tc=Inf;
for n=1:numel(t)
  lo=max(1,n-baseN); base=mean(serv(lo:n));
  if (base-serv(n)>=dropThr) && (rsrp(n)>rsrpFloor), run=run+1; else, run=0; end
  if run>=need, tc=t(n); return; end
end
end
function g=gapn(x,t,gapP,gapDly,aL3gap), [mg,~,~,sm]=inter_rat_meas_gap(x,t,gapP,0,gapDly); g=l3_gapfilt(mg,sm,aL3gap); end
function a=avn(x,t,gapP,gapDly), [~,a,~,~]=inter_rat_meas_gap(x,t,gapP,0,gapDly); a=logical(a(:)); end
function tt=b2fire(fs,gn,Th1,Th2,Hys,av,need,t)
fs=fs(:); gn=gn(:); av=logical(av(:)); entry=(fs+Hys<Th1)&(gn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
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
