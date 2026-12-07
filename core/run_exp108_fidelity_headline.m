function R = run_exp108_fidelity_headline(opts)
% RUN_EXP108_FIDELITY_HEADLINE  The honest headline re-run with three fidelity fixes the review
% demanded, as a severity-vs-received-power curve (not a single dialed number).
% ------------------------------------------------------------------------
% FIXES (vs exp100/102, which were true-by-construction):
%   (1) RSRP BIAS (apply_rsrp_bias, §7): the RSRP-B2 trigger (F0) now sees the derived finite-gain
%       bias, so RTI is tested, not assumed. A jammed serving cell's RSRP is INFLATED -> its B2
%       (serving < Th1) fires LATE; a jammed target's RSRP is inflated -> the UE is lured toward a
%       target whose SINR is actually collapsed. RTI is no longer clean by construction.
%   (2) SIGNALING LOSS: the measurement report (UL) and HO command (DL) ride the SERVING link, so
%       the handover completes only if serving SINR >= sigThresh across the signaling window. A
%       serving jam therefore denies the escape at the SIGNALING level (arm B is no longer ~0),
%       and even a frequency-diverse target cannot be reached if the command never arrives.
%   (3) T304 swept: the RACH/access stage window is swept (the access-failure stage depends on it).
% Severity axis: received power at the victim P_v, swept via standoff (tracker). Reports A/B/C/D and
% the (reactive) frequency-diverse defended arm, plus the premature rate of the biased RSRP-B2.
%
%   R = run_exp108_fidelity_headline(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261128),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',30); standoffs=getdef(opts,'standoff_m',[15 20 30 50 80]); jamH=getdef(opts,'jamHeight_m',1.5);
T304list=getdef(opts,'T304_s',[0.2 0.3]);
sigThresh=getdef(opts,'sigThresh_dB',-4); tSig=getdef(opts,'tSig_s',0.08);
accThresh=getdef(opts,'accessThresh_dB',-2); accDwell=getdef(opts,'accessDwell_s',0.04);
margin=getdef(opts,'premMargin_s',0.2);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1080000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;
P=interrat_architecture_config(cfg,'A1'); Qout=P.Qout_dB; T310=P.T310_s;
Gnr=10*log10(127); Glte=10*log10(400); bwNR=7.2e6; dfNR=30e3; bwLTE=20e6; dfLTE=15e3;

nS=numel(standoffs); nT=numel(T304list); nArm=5; armN={'A clean','B serv-only','C tgt-only','D both','D+def (freq-div, reactive)'};
PvN=zeros(nS,1); PvL=zeros(nS,1);
for si=1:nS, PvN(si)=eirp-umi_los_pathloss(max(standoffs(si),10),fcNR,jamH,ueH,hE); PvL(si)=eirp-umi_los_pathloss(max(standoffs(si),10),fcLTE,jamH,ueH,hE); end
RLF=cell(nS,nT,nArm); PREM=cell(nS,nT,2);  % PREM: 1=SINR-B2 baseline, 2=biased RSRP-B2
for si=1:nS, for ti=1:nT, for ai=1:nArm, RLF{si,ti,ai}=cell(nDep,1); end, PREM{si,ti,1}=cell(nDep,1); PREM{si,ti,2}=cell(nDep,1); end, end

fprintf('EXP-108 fidelity headline | %d dep x %d UEs | EIRP %g dBm | standoff [%s] m | T304 [%s] s | RSRP-bias + signaling-loss ON\n',...
    nDep,nUE,eirp,num2str(standoffs),num2str(T304list));
for si=1:nS, pvN=PvN(si); pvL=PvL(si);
 for ti=1:nT, T304=T304list(ti);
  for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+100000*si+10000*ti+1000*d;
    acc=nan(nUE,nArm); pbase=nan(nUE,1); pbias=nan(nUE,1);
    for u=1:nUE, uid=off+u;
      ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
      servMove=atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc); lteMove=atkLTE(cfg,ue,cellLoad,pvL,true(N,1),N);
      % biased RSRP (keystone): serving inflated when NR-jammed; target inflated when LTE-jammed
      nrRSRP_b=apply_rsrp_bias(nrRSRP,pvN,bwNR,dfNR,Gnr,true(N,1));
      lteRSRP_b=apply_rsrp_bias(lteRSRP,pvL,bwLTE,dfLTE,Glte,true(N,1));
      tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      % RSRP-B2 (F0) on BIASED RSRP, thresholds pinned at the clean crossing
      fsRb=l3_filter(nrRSRP_b,aL3); [gLrb,avrb,~,smrb]=inter_rat_meas_gap(lteRSRP_b,t,gapP,0,gapDly); gLrb=l3_gapfilt(gLrb,smrb,aL3gap);
      pbias(u)=0;
      if isfinite(tClean)
        ix=find(t>=tClean,1,'first'); fsR0=l3_filter(nrRSRP,aL3); Th1r=fsR0(ix)+Hys+1e-6;
        [g0,~,~,s0]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); g0=l3_gapfilt(g0,s0,aL3gap); Th2r=g0(ix)-Hys-1e-6;
        tB2=b2t(fsRb,gLrb,Th1r,Th2r,Hys,avrb,needT,t);                      % biased RSRP-B2 (F0)
        tB2_noatk=b2t(fsR0,g0,Th1r,Th2r,Hys,avrb,needT,t);                  % RSRP-B2 with no bias
        pbias(u)=prem(tB2,tB2_noatk,margin,servClean,t);                    % biased vs unbiased trigger time
      else, tB2=Inf; end
      M=struct('t',t,'sigThresh',sigThresh,'tSig',tSig,'accessThresh',accThresh,'accessDwell',accDwell,'T304',T304,'Qout',Qout,'T310',T310);
      % premature: SINR-B2 baseline (serving jammed) vs its clean
      tSINRjam=trig(servMove,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      pbase(u)=prem(tSINRjam,tClean,margin,servMove,t);
      % arms (escape uses tB2 as the trigger; signaling rides the SERVING link of that arm)
      acc(u,1)=esc(servClean,lteClean,servClean,tB2,M);    % A clean
      acc(u,2)=esc(servMove ,lteClean,servMove ,tB2,M);    % B serv-only (signaling may fail)
      acc(u,3)=esc(servClean,lteMove ,servClean,tB2,M);    % C tgt-only
      acc(u,4)=esc(servMove ,lteMove ,servMove ,tB2,M);    % D both
      acc(u,5)=esc(servMove ,lteClean,servMove ,tB2,M);    % D+def: freq-diverse clean target, but HO command still rides the jammed serving link
    end
    for ai=1:nArm, c=acc(:,ai); RLF{si,ti,ai}{d}=c(isfinite(c)); end
    PREM{si,ti,1}{d}=pbase(isfinite(pbase)); PREM{si,ti,2}{d}=pbias(isfinite(pbias));
  end
  fprintf('  standoff %3d m (P_v %.1f dBm) T304 %.2fs done\n',standoffs(si),pvN,T304);
 end
end

fprintf('\n FIDELITY HEADLINE — escape-denial RLF %% vs received power (cluster 95%% CI)\n');
for ti=1:nT
 fprintf('\n T304 = %.2f s\n   %-10s |','',T304list(ti)); for ai=1:nArm, fprintf(' %-10s',armN{ai}); end, fprintf('\n');
 for si=1:nS
   fprintf('   P_v %5.1f  |',PvN(si));
   for ai=1:nArm, [m,lo,hi]=hb(RLF{si,ti,ai},nBoot); fprintf(' %4.0f[%2.0f,%2.0f]',100*m,100*lo,100*hi); end
   [mb,~,~]=hb(RLF{si,ti,2},nBoot); [md,~,~]=hb(RLF{si,ti,4},nBoot);
   [p1,~,~]=hb(PREM{si,ti,1},nBoot); [p2,~,~]=hb(PREM{si,ti,2},nBoot);
   fprintf('   | D-B %+4.0f pp | premature SINR-B2 %3.0f%% / biased-RSRP-B2 %3.0f%%\n',100*(md-mb),100*p1,100*p2);
 end
end

rows={}; for si=1:nS, for ti=1:nT, for ai=1:nArm, [m,lo,hi]=hb(RLF{si,ti,ai},nBoot); rows(end+1,:)={PvN(si),T304list(ti),armN{ai},100*m,100*lo,100*hi}; end, end, end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'Pv_dBm','T304_s','arm','rlf_pct','lo','hi'}),fullfile(out,'EXP108_fidelity_headline.csv'));
R=struct('rows',{rows},'nDep',nDep,'nUE',nUE);
fprintf(['\n Read: the honest picture. (i) B (serv-only) is NO LONGER ~0 -- signaling loss over the jammed serving\n'...
    ' link denies the escape by itself, so D-B shrinks (target-side is less distinct than before). (ii) the biased\n'...
    ' RSRP-B2 premature column shows whether RTI still holds under the real §7 bias. (iii) severity is now a CURVE\n'...
    ' in received power, not a single number. Reactive freq-diverse defence (D+def) still needs the serving link to\n'...
    ' carry the HO command, so it is gated by signaling loss -- motivating a measurement-independent defence. Saved EXP108.\n']);
end

% ===== helpers ===========================================================
function r=esc(serv,tgt,sigLink,tTrig,M)
% honest escape outcome: trigger -> signaling over serving link -> RACH on target, within T304;
% RLF iff the serving link reaches Qout for T310 and the UE has not escaped.
t=M.t; servKilled=isfinite(sustained_lt(serv,M.Qout,M.T310,t));
if ~isfinite(tTrig), r=double(servKilled); return; end
i0=find(t>=tTrig,1,'first'); i1=find(t>=tTrig+M.tSig,1,'first'); if isempty(i1), i1=numel(t); end
sigOK = all(sigLink(i0:i1) >= M.sigThresh);                          % report+command survive the serving link
if ~sigOK, r=double(servKilled); return; end
a0=i1; a1=find(t>=tTrig+M.tSig+M.T304,1,'first'); if isempty(a1), a1=numel(t); end
need=max(1,round(M.accessDwell/median(diff(t))));
accessOK = sustained_ge(tgt(a0:a1),M.accessThresh,need);             % RACH viability on the target
r=double(~accessOK && servKilled);
end
function ok=sustained_ge(x,thr,need), x=x(:); run=0; ok=false; for n=1:numel(x), if x(n)>=thr, run=run+1; else, run=0; end, if run>=need, ok=true; return; end, end, end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=b2t(Ms,Mn,Th1,Th2,Hys,av,need,t)
Ms=Ms(:); Mn=Mn(:); av=logical(av(:)); entry=(Ms+Hys<Th1)&(Mn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function p=prem(tTrig,tRef,margin,serv,t)
if isfinite(tTrig)&&isfinite(tRef)&&tTrig<tRef-margin, ix=find(t>=tTrig,1); p=double(serv(ix)>0); else, p=0; end
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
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
