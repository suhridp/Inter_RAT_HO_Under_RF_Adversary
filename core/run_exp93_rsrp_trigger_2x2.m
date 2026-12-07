function R = run_exp93_rsrp_trigger_2x2(opts)
% RUN_EXP93_RSRP_TRIGGER_2x2  Does the attack depend on the (non-default) SINR-
% triggered B2? (reviewer #2). We re-run the RLF 2x2 with an RSRP-TRIGGERED B2 --
% the attack-invariant trigger that RTI advocates -- and show which mechanisms
% survive.
%
% Under an RSRP-triggered B2 the TRIGGER is computed on RSRP (signal-only, so the
% jammer cannot move it), while ACCESS (RACH viability) and RLF are still on SINR
% (which the jammer does lower). Consequences:
%   M1 (premature trigger): GONE -- a jammer cannot advance an RSRP-triggered B2.
%   M2 (escape denial): SURVIVES -- B2-2 fires on the (invariant) target RSRP, so
%       the UE attempts the handover, but the jammed target is not RACH-viable, so
%       ACCESS FAILS -> RLF. Escape denial is thus trigger-quantity-agnostic.
% The RSRP thresholds are calibrated per-UE to the clean SINR-B2 crossing (as in
% exp41), so the clean handover timing matches the SINR config and the comparison
% is fair.
%
%   R = run_exp93_rsrp_trigger_2x2(struct('nDep',6,'nUEPerDep',30))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
epreFrac=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac; cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nDep=getdef(opts,'nDep',6); nUE=getdef(opts,'nUEPerDep',30);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20 15]);
servJam=getdef(opts,'servJam_dBm',-50); tgtJam=getdef(opts,'tgtJam_dBm',-50);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',3000); idBase=930000;
Th1=12; Th2=8; Hys=2; ttt=0.320;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
A=cell(nDep,1); B=cell(nDep,1); C=cell(nDep,1); D=cell(nDep,1); prem=cell(nDep,1);
fprintf('== EXP-93 RLF 2x2 under RSRP-TRIGGERED B2 | %d dep x %d UE | EPRE %.0f%% ==\n',nDep,nUE,100*epreFrac);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  a=nan(nUE,1); b=nan(nUE,1); c=nan(nUE,1); dd=nan(nUE,1); pm=nan(nUE,1);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    servJamT=atkNR(cfg,ue,cellLoad,servJam,true(N,1),sc);
    lteJamT =atkLTE(cfg,ue,cellLoad,tgtJam,true(N,1),N);
    % --- calibrate RSRP thresholds to the clean SINR-B2 crossing ---
    tcS=trigSINR(servClean,lteClean,aL3,aL3gap,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    [tR,Th1p,Th2p]=rsrpTrig(nrRSRP,lteRSRP,aL3,aL3gap,gapP,gapDly,t,Hys,ttt,tcS);  % invariant trigger time
    % --- 2x2 scored with RLF on SINR, trigger time = RSRP trigger (invariant) ---
    a(u)=rlfAt(t,servClean,lteClean,tR,P,Qout,T310);
    b(u)=rlfAt(t,servJamT, lteClean,tR,P,Qout,T310);
    c(u)=rlfAt(t,servClean,lteJamT, tR,P,Qout,T310);
    dd(u)=rlfAt(t,servJamT,lteJamT, tR,P,Qout,T310);
    % --- M1 test: does the ATTACK advance the trigger? Serving-jam SINR trigger vs clean ---
    tcSa=trigSINR(servJamT,lteClean,aL3,aL3gap,gapP,gapDly,t,Th1,Th2,Hys,ttt);   % SINR trigger under serving jam
    if isfinite(tcS)&&isfinite(tcSa), pm(u)=double((tcS-tcSa)>0.1); end          % premature on SINR (attack-advanced)
    % the RSRP trigger is attack-invariant (nrRSRP unchanged by the jammer), so its attack-advance is 0 by construction
  end
  A{d}=fin(a); B{d}=fin(b); C{d}=fin(c); D{d}=fin(dd); prem{d}=fin(pm);
  fprintf('  dep %d done\n',d);
end
fprintf('\n RLF 2x2 under RSRP-triggered B2 (cluster 95%% CI):\n');
pr('(A) serving CLEAN / target CLEAN ',A,nBoot);
pr('(B) serving JAMMED / target CLEAN',B,nBoot);
pr('(C) serving CLEAN / target JAMMED',C,nBoot);
pr('(D) serving JAMMED / target JAMMED',D,nBoot);
[mb,lb,hbB]=hb(B,nBoot); [md,ld,hd]=hb(D,nBoot);
fprintf('\n escape-denial effect (D - B) = %+.1f pp  (does escape denial survive an RSRP trigger?)\n',100*(md-mb));
fprintf(' M1 premature rate under serving jam: SINR-triggered B2 = %.1f%%  vs  RSRP-triggered B2 = 0%% (RSRP invariant)\n',100*hb(prem,nBoot));
if ld>hbB, fprintf(' VERDICT: escape denial (M2) SURVIVES the RSRP trigger via access failure; only M1 (premature) vanishes.\n');
else, fprintf(' VERDICT: under RSRP trigger the both-link effect collapses -- report that the attack is SINR-trigger-specific.\n'); end
R=struct('A',rate(A),'B',rate(B),'C',rate(C),'D',rate(D),'escapeDenial_pp',100*(md-mb),'prematureRate_pct',100*hb(prem,nBoot));
end

% ===== RSRP-trigger + scoring ===========================================
function [tt,Th1p,Th2p]=rsrpTrig(nrRSRP,lteRSRP,aL3,aL3gap,gapP,gapDly,t,Hys,ttt,tcS)
fs=l3_filter(nrRSRP,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,aL3gap);
Th1p=NaN; Th2p=NaN; tt=Inf;
if isfinite(tcS)
  ix=find(t>=tcS,1); if ~isempty(ix), Th1p=fs(ix)+Hys+1e-6; Th2p=gn(ix)-Hys-1e-6;
    tt=b2_event_rel19(fs,gn,Th1p,Th2p,Hys,t,ttt,0,0,av); end
end
end
function tt=trigSINR(serv,lte,aL3,aL3gap,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,aL3gap);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function r=rlfAt(t,serv,lte,tTrig,P,Qout,T310)
HO=inter_rat_ho_procedure(t,serv,lte,tTrig,P);
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
escaped=ismember(HO.outcome,{'SUCCESS','REDIRECT'});
r=double(strcmp(HO.outcome,'RLF') || (servKilled && ~escaped));
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function pr(name,grp,nBoot), [m,lo,hi]=hb(grp,nBoot); fprintf('  %-34s : %5.1f%% [%.1f, %.1f]\n',name,100*m,100*lo,100*hi); end
function r=rate(grp), p=cell2mat(cellfun(@(x)x(:),grp(:),'uni',0)); p=p(isfinite(p)); if isempty(p), r=NaN; else, r=100*mean(p); end, end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); Dn=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if Dn<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(Dn,Dn,1); vals=[]; for dd=rs.', g=grp{dd}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
