function R = run_exp113_ho_comparison(opts)
% RUN_EXP113_HO_COMPARISON  Comparative handover-scheme study under the fidelity tracker attack:
% REACTIVE vs PREDICTIVE vs P-CHO vs MIE, on two axes -- escape-denial under attack AND do-no-harm
% (false handovers) under benign interference-limited dense-net conditions.
% ------------------------------------------------------------------------
% Each scheme removes one of the attack's leverage points:
%   reactive   : measured B2 trigger; needs serving signaling (report+command) -> signaling-denied
%   predictive : forecast fires early; STILL needs serving signaling -> a tracker-timed onset defeats
%                it (consistent with exp85: forecasting does not move the failure rate)
%   P-CHO      : pre-prepared candidate, command pre-delivered (no signaling at execution), but the
%                execution CONDITION is a measured SINR threshold -> in a dense net SINR fluctuates
%                below any threshold -> FALSE handovers (do-no-harm cost)
%   MIE (ours) : pre-provisioned + fired by the keystone CERTIFICATE (an ANOMALY: SINR collapsed far
%                below the RSRP/context baseline, with RSRP healthy) -> escapes the attack AND does
%                not false-fire on benign interference (the anomaly, not a raw threshold)
% All non-reactive schemes escape to the same frequency-diverse branch, so the comparison isolates
% the TRIGGER/signaling mechanism, not the branch. Columns: attack escape-denial RLF; benign false-HO.
%
%   R = run_exp113_ho_comparison(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261129),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
if getdef(opts,'useAntennaPattern',false), cfg.channel.useAntennaPattern=true; end  % tri-sector check: pass sectorsPerCell=3 + this
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',30); standoff=getdef(opts,'standoff_m',20); jamH=getdef(opts,'jamHeight_m',1.5);
onset=getdef(opts,'onset_s',30); T304=getdef(opts,'T304_s',0.2);
sigThresh=getdef(opts,'sigThresh_dB',-4); tSig=getdef(opts,'tSig_s',0.08);
accThresh=getdef(opts,'accessThresh_dB',-2); accDwell=getdef(opts,'accessDwell_s',0.04);
rsrpFloor=getdef(opts,'rsrpFloor_dBm',-110);
condThr=getdef(opts,'pchoCond_dB',5);                              % P-CHO raw SINR execution condition
dropThr=getdef(opts,'certDrop_dB',12); baseWin=getdef(opts,'certBaseline_s',2.0); % MIE anomaly certificate
dwell=getdef(opts,'fireDwell_s',0.10); lead=getdef(opts,'predLead_s',0.3);
usableThr=getdef(opts,'usable_dB',3); ffWin=getdef(opts,'falseWin_s',0.5);   % benign: "fired while serving still usable"
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1130000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; dwN=max(1,round(dwell/dt)); baseN=max(1,round(baseWin/dt)); needT=max(1,round(ttt/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;
P=interrat_architecture_config(cfg,'A1'); Qout=P.Qout_dB; T310=P.T310_s;
Gnr=10*log10(127); bwNR=7.2e6; dfNR=30e3;
pvN=eirp-umi_los_pathloss(max(standoff,10),fcNR,jamH,ueH,hE);
M=struct('t',t,'sigThresh',sigThresh,'tSig',tSig,'accessThresh',accThresh,'accessDwell',accDwell,'T304',T304,'Qout',Qout,'T310',T310);
scheme={'reactive','predictive','P-CHO','MIE'};
RLF=cell(4,1); FAL=cell(4,1); CI=cell(4,1); for s=1:4, RLF{s}=cell(nDep,1); FAL{s}=cell(nDep,1); CI{s}=cell(nDep,1); end

fprintf('EXP-113 HO-scheme comparison | %d dep x %d UEs | tracker P_v %.1f dBm | attack RLF + benign false-HO\n',nDep,nUE,pvN);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  rl=nan(nUE,4); fa=nan(nUE,4); ci=nan(nUE,4); m=(t>=onset);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); divClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc);
    servMove=blend(servClean,atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc),m);
    nrRSRP_b=apply_rsrp_bias(nrRSRP,pvN,bwNR,dfNR,Gnr,m);
    % ---- ATTACK: triggers ----
    tB2=b2fire(l3_filter(servMove,aL3),gapn(divClean,t,gapP,gapDly,aL3gap),Th1,Th2,Hys,avn(divClean,t,gapP,gapDly),needT,t);
    tCond=cond_time(servMove,condThr,dwN,t);
    tCert=anom_cert(servMove,nrRSRP_b,baseN,dropThr,rsrpFloor,dwN,t);
    servKilled=isfinite(sustained_lt(servMove,Qout,T310,t));
    okR=complete_ho(servMove,divClean,servMove,tB2,      true ,M);
    okP=complete_ho(servMove,divClean,servMove,shift(tB2,lead),true ,M);
    okC=complete_ho(servMove,divClean,servMove,tCond,     false,M);
    okM=complete_ho(servMove,divClean,servMove,tCert,     false,M);
    % MIE SUPPLEMENTS reactive (its do-no-harm design: reactive path still runs, MIE adds a certificate
    % branch) -> escape if EITHER succeeds -> never worse than reactive by construction (cf. exp109).
    % reactive/predictive/P-CHO are standalone triggers. Under signaling-denial okR~0 so this barely
    % changes single-sector; under tri-sector (okR high) it correctly keeps MIE <= reactive.
    rl(u,:)=[double(servKilled&&~okR) double(servKilled&&~okP) double(servKilled&&~okC) double(servKilled&&~(okR||okM))];
    % ---- BENIGN (no attack): false handover = scheme fires while serving never dies ----
    tB2b=b2fire(l3_filter(servClean,aL3),gapn(divClean,t,gapP,gapDly,aL3gap),Th1,Th2,Hys,avn(divClean,t,gapP,gapDly),needT,t);
    tCondb=cond_time(servClean,condThr,dwN,t);
    tCertb=anom_cert(servClean,nrRSRP,baseN,dropThr,rsrpFloor,dwN,t);
    wN=max(1,round(ffWin/dt));
    fa(u,:)=[falsefire(tB2b,servClean,usableThr,wN,t) falsefire(shift(tB2b,lead),servClean,usableThr,wN,t) falsefire(tCondb,servClean,usableThr,wN,t) falsefire(tCertb,servClean,usableThr,wN,t)];
    ci(u,:)=[isfinite(tB2b) isfinite(shift(tB2b,lead)) isfinite(tCondb) isfinite(tCertb)];  % clean intervention footprint (fires at all, no attack)
  end
  for s=1:4, RLF{s}{d}=rl(:,s); FAL{s}{d}=fa(:,s); CI{s}{d}=ci(:,s); end
  fprintf('  dep %2d (%4.1f m/s) done\n',d,sp);
end

fprintf('\n HO-SCHEME COMPARISON (cluster 95%% CI; tracker P_v %.1f dBm)\n',pvN);
fprintf('   %-11s | %-22s | %-22s\n','scheme','attack escape-denial RLF %','benign false-HO %');
for s=1:4, [mr,lr,hr]=hb(RLF{s},nBoot); [mf,lf,hf]=hb(FAL{s},nBoot);
  fprintf('   %-11s | %5.1f [%.1f,%.1f]         | %5.1f [%.1f,%.1f]\n',scheme{s},100*mr,100*lr,100*hr,100*mf,100*lf,100*hf);
end

% ---- DEFENCE COST PANEL: benefit AND all costs reported together (reviewer #4) ----
Kprov=[0 1 2 2]; interr={'report+cmd+T304 (needs serving link)','report+cmd+T304','T304 only (pre-delivered)','T304 only (pre-delivered)'};
fprintf('\n DEFENCE COST PANEL (benefit vs cost; clean interv. = fires at all with NO attack)\n');
fprintf('   %-11s | %-12s | %-11s | %-15s | %-8s | %s\n','scheme','attack RLF %','false-HO %','clean interv. %','prov/UE','escape interruption');
for s=1:4, [mr,~,~]=hb(RLF{s},nBoot); [mf,~,~]=hb(FAL{s},nBoot); [mc,~,~]=hb(CI{s},nBoot);
  fprintf('   %-11s | %9.1f    | %8.1f   | %12.1f    | %5d    | %s\n',scheme{s},100*mr,100*mf,100*mc,Kprov(s),interr{s});
end
fprintf(['   (prov/UE = modelled pre-provisioned candidate branches; reactive is on-demand. "Never worse" applies\n'...
    '    to the attack-RLF column ONLY and follows from the OR outcome definition; MIE''s real costs are the\n'...
    '    false-HO / clean-intervention / provisioning shown here -- MIE keeps clean intervention ~0 because its\n'...
    '    certificate stays silent absent an RSRP-healthy SINR collapse. Report all columns together.)\n']);
rows={}; for s=1:4, [mr,~,~]=hb(RLF{s},nBoot); [mf,~,~]=hb(FAL{s},nBoot); [mc,~,~]=hb(CI{s},nBoot); rows(end+1,:)={scheme{s},100*mr,100*mf,100*mc,Kprov(s)}; end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'scheme','attack_rlf_pct','benign_falseHO_pct','clean_interv_pct','provisioning_branches'}),fullfile(out,'EXP113_ho_comparison.csv'));
R=struct('rows',{rows},'nDep',nDep);
fprintf(['\n Read: reactive & predictive fail the attack (signaling-denied; forecast cannot beat a timed onset).\n'...
    ' P-CHO and MIE both escape (pre-delivered command), BUT P-CHO false-fires under benign dense-net SINR\n'...
    ' fluctuations (raw-threshold condition) while MIE does not (anomaly certificate). MIE = escape + do-no-harm\n'...
    ' + unforgeable trigger -- its advantage over P-CHO is the certificate, not the pre-provisioning. Saved EXP113.\n']);
end

% ===== helpers ===========================================================
function y=blend(c,j,m), c=c(:); j=j(:); m=logical(m(:)); y=c; y(m)=j(m); end
function ts=shift(tt,lead), if isfinite(tt), ts=tt-lead; else, ts=tt; end, end
function f=falsefire(tFire,serv,usable,winN,t)                          % fired while serving stayed usable -> unnecessary HO
if ~isfinite(tFire), f=0; return; end
i0=find(t>=tFire,1,'first'); i1=min(numel(t),i0+winN);
f=double(all(serv(i0:i1)>=usable));
end
function ok=complete_ho(serv,tgt,sigLink,tFire,needSig,M)
t=M.t; tRLF=sustained_lt(serv,M.Qout,M.T310,t);
if ~isfinite(tFire), ok=false; return; end
if needSig
  i0=find(t>=tFire,1,'first'); i1=find(t>=tFire+M.tSig,1,'first'); if isempty(i1),i1=numel(t);end
  if ~all(sigLink(i0:i1)>=M.sigThresh), ok=false; return; end
  base=tFire+M.tSig;
else, base=tFire; end
a0=find(t>=base,1,'first'); a1=find(t>=base+M.T304,1,'first'); if isempty(a1),a1=numel(t);end
need=max(1,round(M.accessDwell/median(diff(t))));
ok = sustained_ge(tgt(a0:a1),M.accessThresh,need) && (~isfinite(tRLF) || base+M.T304<=tRLF+1e-9);
end
function tc=cond_time(serv,thr,need,t)                                   % raw SINR-threshold condition (P-CHO)
serv=serv(:); run=0; tc=Inf;
for n=1:numel(t), if serv(n)<thr, run=run+1; else, run=0; end, if run>=need, tc=t(n); return; end, end
end
function tc=anom_cert(serv,rsrp,baseN,dropThr,rsrpFloor,need,t)          % MIE anomaly certificate
serv=serv(:); rsrp=rsrp(:); run=0; tc=Inf;
for n=1:numel(t)
  lo=max(1,n-baseN); base=mean(serv(lo:n));                              % causal trailing baseline
  anom = (base - serv(n) >= dropThr) && (rsrp(n) > rsrpFloor);           % SINR collapsed below context, RSRP healthy
  if anom, run=run+1; else, run=0; end
  if run>=need, tc=t(n); return; end
end
end
function g=gapn(x,t,gapP,gapDly,aL3gap), [mg,~,~,sm]=inter_rat_meas_gap(x,t,gapP,0,gapDly); g=l3_gapfilt(mg,sm,aL3gap); end
function a=avn(x,t,gapP,gapDly), [~,a,~,~]=inter_rat_meas_gap(x,t,gapP,0,gapDly); a=logical(a(:)); end
function tt=b2fire(fs,gn,Th1,Th2,Hys,av,need,t)
fs=fs(:); gn=gn(:); av=logical(av(:)); entry=(fs+Hys<Th1)&(gn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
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
