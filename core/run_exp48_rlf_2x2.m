function R = run_exp48_rlf_2x2(opts)
% RUN_EXP48_RLF_2x2  The RLF 2x2 both reviews demanded: does TARGET-side interference
% actually matter for RLF, or does serving-only jamming already saturate?
% ------------------------------------------------------------------------
% Four conditions, each scored for RLF against the SAME per-UE trajectory, cluster CI:
%   (A) serving CLEAN  / target CLEAN   -> baseline (expect ~0).
%   (B) serving JAMMED / target CLEAN   -> can the UE ESCAPE to a healthy LTE? If yes,
%       serving-only RLF is LOW (the UE hands over before the serving link kills it).
%   (C) serving CLEAN  / target JAMMED  -> does target suppression ALONE cause RLF? With a
%       healthy serving link the UE simply stays on NR -> expect ~0 (NOT RLF).
%   (D) serving JAMMED / target JAMMED  -> the escape is BLOCKED and the serving link dies
%       -> RLF. If (D) >> (B), the contribution is proven: target interference causes RLF
%       by DENYING THE ESCAPE, not by adding power. If (B) already ~100%, the claim
%       collapses (serving-only is enough) -- and the paper must say so.
%
% RLF scoring: the UE is in RLF if the HO procedure returns RLF, OR the serving link is
% genuinely killed (serving SINR < Qout sustained for T310) AND the UE did not complete a
% successful handover/redirection (it is stuck on the dying NR link). RLM N310/N311 is NOT
% modelled -- this is a serving-link-death abstraction (see the doc's standards caveats).
%
%   R = run_exp48_rlf_2x2(struct('nDep',6,'nUEPerDep',30))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
% EPRE override (audit 2026-11-25): lets the 2x2 run at a realistic equal-EPRE
% (~0.10) instead of the 1% default, to separate serving-decay-gated RLF from
% target-jammer power. Default keeps the historical 1% so existing runs are unchanged.
epreFrac=getdef(opts,'epreFrac',cfg.nr.referenceSignal.rsAllocationFraction);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac;
cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nDep=getdef(opts,'nDep',6); nUE=getdef(opts,'nUEPerDep',30);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20 15]);
servJam_dBm=getdef(opts,'servJam_dBm',-50); tgtJam_dBm=getdef(opts,'tgtJam_dBm',-50);
aL3=getdef(opts,'l3Coeff',0.1294); gapP=getdef(opts,'gapPeriod_s',0.080); gapDly=getdef(opts,'measDelay_s',0.006);
nBoot=getdef(opts,'nBoot',3000); idBase=getdef(opts,'idBase',330000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;

A=cell(nDep,1); B=cell(nDep,1); C=cell(nDep,1); D=cell(nDep,1); nTot=0;
fprintf('EXP-48 RLF 2x2 | %d dep x %d UEs | serving jam %g | target jam %g (sustained)\n', nDep,nUE,servJam_dBm,tgtJam_dBm);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  a=nan(nUE,1); b=nan(nUE,1); c=nan(nUE,1); dd=nan(nUE,1);
  for u=1:nUE, uid=off+u; nTot=nTot+1;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC;
    servJam=atkNR(cfg,ue,cellLoad,servJam_dBm,true(N,1),sc);        % serving NR killed (sustained)
    lteJam =atkLTE(cfg,ue,cellLoad,tgtJam_dBm,true(N,1),N);         % target LTE suppressed (sustained)
    a(u)=rlf(t,servClean,lteClean,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);   % clean/clean
    b(u)=rlf(t,servJam,  lteClean,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);   % jammed/clean
    c(u)=rlf(t,servClean,lteJam, P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);    % clean/jammed
    dd(u)=rlf(t,servJam, lteJam, P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);    % jammed/jammed
  end
  A{d}=fin(a); B{d}=fin(b); C{d}=fin(c); D{d}=fin(dd);
  fprintf('  dep %d (%4.1f m/s) done\n', d, sp);
end

fprintf('\n RLF 2x2 (n=%d UEs, %d deployments; cluster-bootstrap 95%% CI)\n', nTot, nDep);
pr(' (A) serving CLEAN  / target CLEAN  ', A, nBoot);
pr(' (B) serving JAMMED / target CLEAN  ', B, nBoot);
pr(' (C) serving CLEAN  / target JAMMED ', C, nBoot);
pr(' (D) serving JAMMED / target JAMMED ', D, nBoot);
[mb,lb,hb_]=hb(B,nBoot); [md,ld,hd]=hb(D,nBoot);
fprintf('\n  escape-denial effect (D - B): %+.1f pp  [does target jamming add RLF beyond serving-only?]\n', 100*(md-mb));
if ld>hb_
    fprintf('  VERDICT: target interference MATTERS -- both-link RLF CI (%.1f) exceeds serving-only CI (%.1f).\n', 100*ld,100*hb_);
    fprintf('           RLF is caused by DENYING THE ESCAPE, not by serving-link power alone.\n');
else
    fprintf('  VERDICT: serving-only already saturates (CIs overlap) -- target-suppression claim does NOT hold; say so.\n');
end
T=cell2table([{'A_clean_clean',rate(A)};{'B_servjam_tgtclean',rate(B)};{'C_servclean_tgtjam',rate(C)};{'D_both',rate(D)}], ...
    'VariableNames',{'condition','rlf_pct'});
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(T,fullfile(out,'EXP48_rlf_2x2.csv'));
R=struct('T',T,'n',nTot,'nDep',nDep);
fprintf(['\n Read: the honest test of the two-sided RLF claim. (B) serving-only should be LOW (the UE escapes to\n'...
    ' clean LTE); (C) target-only should be ~0 (healthy serving stays); (D) both-link high. If (D) >> (B) the\n'...
    ' contribution holds: target interference causes RLF by blocking the escape. If (B) is already high, the\n'...
    ' two-sided claim fails and must be dropped. RLM N310/N311 not modelled (serving-death abstraction). Saved EXP48.\n']);
end

% ===== helpers ===========================================================
function r=rlf(t,serv,lte,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt)
tTrig=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
HO=inter_rat_ho_procedure(t,serv,lte,tTrig,P);
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
escaped=ismember(HO.outcome,{'SUCCESS','REDIRECT'});
r=double(strcmp(HO.outcome,'RLF') || (servKilled && ~escaped));
end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3);                                 % serving: continuous 40 ms
[mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly);   % gap RAW LTE neighbour, then
gn=l3_gapfilt(mg,sm,0.242);                             % filter at the 80 ms gap cadence (fc=4)
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function pr(name,grp,nBoot), [m,lo,hi]=hb(grp,nBoot); fprintf('  %-36s : %5.1f%% [%.1f, %.1f]\n', name, 100*m,100*lo,100*hi); end
function r=rate(grp), p=cell2mat(cellfun(@(x)x(:),grp(:),'uni',0)); p=p(isfinite(p)); if isempty(p), r=NaN; else, r=100*mean(p); end, end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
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
