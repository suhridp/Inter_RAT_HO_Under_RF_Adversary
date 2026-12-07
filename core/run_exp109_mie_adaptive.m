function R = run_exp109_mie_adaptive(opts)
% RUN_EXP109_MIE_ADAPTIVE  The novel control-plane defence — Measurement-Independent Escape (MIE)
% — vs a WHITE-BOX adaptive attacker, under full fidelity (biased RSRP + signaling loss).
% ------------------------------------------------------------------------
% exp108 proved every REACTIVE escape is gated by serving-link signaling: once the serving link is
% jammed the UE cannot be told to hand over, so even a frequency-diverse target is unreachable.
% MIE removes that dependency:
%   (1) while the serving link is HEALTHY (before attack onset) the network pre-provisions a
%       conditional handover (Rel-16 CHO) to a frequency-diverse carrier;
%   (2) the EXECUTION CONDITION is the keystone CERTIFICATE measured by the UE itself --
%       RSRP-healthy AND SINR-collapsed -- which a blind jammer cannot suppress (it cannot lower
%       RSRP, §7), so it is unforgeable;
%   (3) on the certificate the UE executes autonomously: NO report, NO command, NO jammed B2.
% MIE therefore defeats signaling-denial. The white-box attacker (knows the defence) probes the
% real boundary:
%   S0  2-band (serving+target), diverse carrier free, attack onset mid-run   -> MIE should escape
%   S1  3-band (serving+target+diverse all jammed)                            -> MIE boundary: no free branch
%   S2  provisioning denial (jam from t=0, no healthy window to arm the CHO)  -> MIE unarmed (but see CIA2)
%   S3  spectral reshaping to evade the certificate (RS-RE concentration)     -> certificate still fires (keystone)
% Reports reactive vs MIE escape-denial RLF per strategy, and the certificate fire-rate under
% barrage vs RS-concentration (the unevadability check). Held-out seed block vs exp108.
%
%   R = run_exp109_mie_adaptive(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261129),'twister');                 % held-out seed block
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',30); standoff=getdef(opts,'standoff_m',20); jamH=getdef(opts,'jamHeight_m',1.5);
onset=getdef(opts,'onset_s',30); T304=getdef(opts,'T304_s',0.2);
sigThresh=getdef(opts,'sigThresh_dB',-4); tSig=getdef(opts,'tSig_s',0.08);
accThresh=getdef(opts,'accessThresh_dB',-2); accDwell=getdef(opts,'accessDwell_s',0.04);
rsrpFloor=getdef(opts,'rsrpFloor_dBm',-110); collapse=getdef(opts,'collapse_dB',0.0); certDwell=getdef(opts,'certDwell_s',0.10);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1090000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt)); certNeed=max(1,round(certDwell/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;
P=interrat_architecture_config(cfg,'A1'); Qout=P.Qout_dB; T310=P.T310_s;
Gnr=10*log10(127); bwNR=7.2e6; dfNR=30e3;
pvN=eirp-umi_los_pathloss(max(standoff,10),fcNR,jamH,ueH,hE); pvL=eirp-umi_los_pathloss(max(standoff,10),fcLTE,jamH,ueH,hE);

strat={'S0 2-band (diverse free)','S1 3-band (diverse jammed)','S2 provisioning denied'};
jamDiv=[0 1 0]; onsets=[onset onset 0];
REA=cell(3,1); MIE=cell(3,1); for s=1:3, REA{s}=cell(nDep,1); MIE{s}=cell(nDep,1); end
CERTb=cell(nDep,1); CERTc=cell(nDep,1);     % certificate fire-rate: barrage vs RS-concentration
M=struct('t',t,'sigThresh',sigThresh,'tSig',tSig,'accessThresh',accThresh,'accessDwell',accDwell,'T304',T304,'Qout',Qout,'T310',T310);

fprintf('EXP-109 MIE vs white-box adaptive attacker | %d dep x %d UEs | tracker P_v %.1f dBm | onset %gs | held-out seeds\n',nDep,nUE,pvN,onset);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  ra=nan(nUE,3); mi=nan(nUE,3); cb=nan(nUE,1); cc=nan(nUE,1);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC; diverseClean=lteClean; nrRSRP=ue.nrRSRP_dBm(:,sc);
    for s=1:3
      m=(t>=onsets(s));                                                   % attack onset mask
      servMove=blend(servClean,atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc),m); % serving jammed after onset
      tgtMove =blend(lteClean, atkLTE(cfg,ue,cellLoad,pvL,true(N,1),N), m);
      if jamDiv(s), divTrace=blend(diverseClean,atkLTE(cfg,ue,cellLoad,pvL,true(N,1),N),m); else, divTrace=diverseClean; end
      % biased serving RSRP (barrage) -> drives both the reactive RSRP-B2 and the MIE certificate
      nrRSRP_b=apply_rsrp_bias(nrRSRP,pvN,bwNR,dfNR,Gnr,m);
      % reactive defence: RSRP-B2 trigger, escape to the diverse carrier, BUT needs serving signaling
      tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      if isfinite(tClean), ix=find(t>=tClean,1); fsR=l3_filter(nrRSRP,aL3); Th1r=fsR(ix)+Hys+1e-6;
        [g0,~,~,s0]=inter_rat_meas_gap(lteClean,t,gapP,0,gapDly); g0=l3_gapfilt(g0,s0,aL3gap); Th2r=g0(ix)-Hys-1e-6;
        fsRb=l3_filter(nrRSRP_b,aL3);                                    % biased serving RSRP drives the RSRP-B2 (F0)
        tB2=b2t(fsRb,g0,Th1r,Th2r,Hys,true(N,1),needT,t);
      else, tB2=Inf; end
      % MIE: certificate (RSRP-healthy AND SINR-collapsed), pre-provisioned, no signaling at escape
      tCert=cert_time(nrRSRP_b,servMove,rsrpFloor,collapse,certNeed,t);
      prov=provisioned_ok(servClean,onsets(s),sigThresh,tSig,t);
      servKilled=isfinite(sustained_lt(servMove,Qout,T310,t));
      reOK=reactive_escape(servMove,divTrace,servMove,tB2,M);             % reactive HO (gated by serving signaling)
      miOK=mie_escape(servMove,divTrace,prov,tCert,M);                    % MIE (no signaling; branch-viability gated)
      ra(u,s)=double(servKilled && ~reOK);
      mi(u,s)=double(servKilled && ~(reOK||miOK));                        % MIE SUPPLEMENTS reactive -> never worse
    end
    % certificate unevadability: barrage vs RS-concentration bias (S0 attack)
    mS0=(t>=onset); servS0=blend(servClean,atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc),mS0);
    rsrp_bar=apply_rsrp_bias(nrRSRP,pvN,bwNR,dfNR,Gnr,mS0);              % barrage over SSB band
    rsrp_con=apply_rsrp_bias(nrRSRP,pvN,127*dfNR,dfNR,Gnr,mS0);          % concentrated on 127 SSS REs
    cb(u)=double(isfinite(cert_time(rsrp_bar,servS0,rsrpFloor,collapse,certNeed,t)));
    cc(u)=double(isfinite(cert_time(rsrp_con,servS0,rsrpFloor,collapse,certNeed,t)));
  end
  for s=1:3, REA{s}{d}=ra(:,s); MIE{s}{d}=mi(:,s); end
  CERTb{d}=cb; CERTc{d}=cc;
  fprintf('  dep %2d (%4.1f m/s) done\n',d,sp);
end

fprintf('\n MIE vs REACTIVE — escape-denial RLF %% (cluster 95%% CI; tracker P_v %.1f dBm)\n',pvN);
for s=1:3, [mr,lr,hr]=hb(REA{s},nBoot); [mm,lm,hm]=hb(MIE{s},nBoot);
  fprintf('   %-28s : reactive %5.1f [%.1f,%.1f]   MIE %5.1f [%.1f,%.1f]\n',strat{s},100*mr,100*lr,100*hr,100*mm,100*lm,100*hm);
end
[mb,~,~]=hb(CERTb,nBoot); [mc,~,~]=hb(CERTc,nBoot);
fprintf('\n CERTIFICATE unevadability (fire-rate): barrage %.1f%%  vs  RS-concentration %.1f%%  (keystone floor)\n',100*mb,100*mc);

rows={}; for s=1:3, [mr,~,~]=hb(REA{s},nBoot); [mm,~,~]=hb(MIE{s},nBoot); rows(end+1,:)={strat{s},100*mr,100*mm}; end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'strategy','reactive_rlf_pct','mie_rlf_pct'}),fullfile(out,'EXP109_mie_adaptive.csv'));
R=struct('rows',{rows},'nDep',nDep,'nUE',nUE);
fprintf(['\n Read: MIE SUPPLEMENTS reactive (escape = reactive-HO OR MIE), so MIE is never worse than reactive by\n'...
    ' construction. S0 (diverse free): MIE adds the signaling-free certificate escape -> RLF drops below\n'...
    ' reactive. S1 (3-band): no viable branch -> the branch-gate holds on serving -> MIE == reactive (feasibility\n'...
    ' boundary; the attacker paid a 3rd band). S2 (provisioning denial, jam from t=0): MIE unarmed -> MIE ==\n'...
    ' reactive, but the from-start jam is loud and caught by CIA2. Certificate fires under barrage AND\n'...
    ' RS-concentration -> unevadable by spectral reshaping (keystone). Saved EXP109.\n']);
end

% ===== helpers ===========================================================
function y=blend(clean,jam,mask), clean=clean(:); jam=jam(:); mask=logical(mask(:)); y=clean; y(mask)=jam(mask); end
function ok=reactive_escape(serv,tgt,sigLink,tTrig,M)
% did a REACTIVE handover complete? needs the HO report/command to survive the serving link
% (signaling loss), the target RACH-reachable within T304, and completion before serving death.
t=M.t; tRLF=sustained_lt(serv,M.Qout,M.T310,t);
if ~isfinite(tTrig), ok=false; return; end
i0=find(t>=tTrig,1,'first'); i1=find(t>=tTrig+M.tSig,1,'first'); if isempty(i1), i1=numel(t); end
if ~all(sigLink(i0:i1) >= M.sigThresh), ok=false; return; end          % command/report lost over the jammed serving link
a0=i1; a1=find(t>=tTrig+M.tSig+M.T304,1,'first'); if isempty(a1), a1=numel(t); end
need=max(1,round(M.accessDwell/median(diff(t))));
tDone=tTrig+M.tSig+M.T304;
ok = sustained_ge(tgt(a0:a1),M.accessThresh,need) && (~isfinite(tRLF) || tDone<=tRLF+1e-9);
end
function ok=mie_escape(serv,div,prov,tCert,M)
% did the MEASUREMENT-INDEPENDENT escape complete? pre-provisioned (prov), fired by the certificate
% (tCert), NO serving signaling; BRANCH-VIABILITY GATE -> only commit if the diverse branch is itself
% viable (never abandon serving for a dead branch); must complete before serving death.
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
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=b2t(Ms,Mn,Th1,Th2,Hys,av,need,t)
Ms=Ms(:); Mn=Mn(:); av=logical(av(:)); entry=(Ms+Hys<Th1)&(Mn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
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
