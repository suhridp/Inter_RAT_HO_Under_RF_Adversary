function R = run_exp49_premature_rigorous(opts)
% RUN_EXP49_PREMATURE_RIGOROUS  Premature-HO with the rigour the review asked for
% (reviewer 2.1): eligible-UE denominator, EARLIER reported separately from UNNECESSARY,
% a QUANTITATIVE usability criterion, and MORE independent deployments.
% ------------------------------------------------------------------------
% Eligible cohort: only UEs whose CLEAN trajectory actually triggers B2 (tClean finite) --
% a UE that never hands over clean cannot hand over "prematurely". The denominator is this
% cohort, printed explicitly.
%
% Two SEPARATE endpoints (not merged):
%   EARLIER       : attacked B2 fires more than `margin` before the clean B2.
%   UNNECESSARY   : EARLIER *and* the CLEAN serving link is still USABLE at the attacked
%                   trigger time. "Usable" is quantitative; reported at TWO thresholds:
%                     - app-level:  clean serving SINR > 0 dB (a decodable-service proxy);
%                     - RLM-level:  clean serving SINR > Qout (-8 dB) (link not failing).
%   Also: mean trigger ADVANCE (s) among EARLIER UEs.
%
% 12 deployments x 25 UEs = 300 UEs -> 12 independent cluster-bootstrap units (vs the
% earlier 5-6), so the CIs are trustworthy rather than nominal.
%
%   R = run_exp49_premature_rigorous(struct('nDep',12,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',12); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]); jam=getdef(opts,'jam_dBm',-60);
aL3=getdef(opts,'l3Coeff',0.1294); gapP=getdef(opts,'gapPeriod_s',0.080); gapDly=getdef(opts,'measDelay_s',0.006);
margin=getdef(opts,'earlyMargin_s',0.2); usableApp=getdef(opts,'usableApp_dB',0.0); usableRLM=getdef(opts,'usableRLM_dB',-8.0);
onMs=getdef(opts,'onMs',160); periodMs=getdef(opts,'periodMs',640);
nBoot=getdef(opts,'nBoot',3000); idBase=getdef(opts,'idBase',340000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t));
cellLoad=cfg.w2.loadActivityFloor*ones(nC,1); burst=(mod((0:N-1)'*dt,periodMs/1e3)<onMs/1e3);

earlier=cell(nDep,1); unnecApp=cell(nDep,1); unnecRLM=cell(nDep,1); advSec=cell(nDep,1);
nElig=0; nAll=0;
fprintf('EXP-49 premature rigorous | %d dep x %d UEs | jam %g | usable @ %g dB (app) / %g dB (RLM)\n', ...
    nDep,nUE,jam,usableApp,usableRLM);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  ea=nan(nUE,1); ua=nan(nUE,1); ur=nan(nUE,1); ad=nan(nUE,1);
  for u=1:nUE, uid=off+u; nAll=nAll+1;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:)); servClean=nrC(:,sc);
    tClean=trig(servClean,lteC,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    if ~isfinite(tClean), continue; end           % ELIGIBLE = clean B2 occurs
    nElig=nElig+1;
    svB=atkNR(cfg,ue,cellLoad,jam,burst,sc); tA=trig(svB,lteC,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    if isfinite(tA) && tA < tClean-margin
        ea(u)=1; ad(u)=tClean-tA;
        idx=find(t>=tA,1); s_now=servClean(idx);
        ua(u)=double(s_now>usableApp); ur(u)=double(s_now>usableRLM);
    else
        ea(u)=0; ua(u)=0; ur(u)=0;
    end
  end
  earlier{d}=fin(ea); unnecApp{d}=fin(ua); unnecRLM{d}=fin(ur); advSec{d}=fin(ad);
  fprintf('  dep %d (%4.1f m/s) done\n', d, sp);
end

fprintf('\n PREMATURE (eligible cohort = %d/%d UEs that hand over clean; %d deployments; cluster 95%% CI)\n', nElig,nAll,nDep);
pr(' EARLIER (attacked B2 > %gs before clean)       ', earlier, nBoot, margin);
pr(' UNNECESSARY @ app-level (serv clean SINR > %gdB)', unnecApp, nBoot, usableApp);
pr(' UNNECESSARY @ RLM-level (serv clean SINR > %gdB)', unnecRLM, nBoot, usableRLM);
fprintf('   mean trigger ADVANCE among EARLIER UEs: %.2f s\n', gm(advSec));
T=cell2table([{'earlier',rate(earlier)};{'unnecessary_app0dB',rate(unnecApp)};{'unnecessary_rlm_qout',rate(unnecRLM)}], ...
    'VariableNames',{'metric','pct_of_eligible'});
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(T,fullfile(out,'EXP49_premature_rigorous.csv'));
R=struct('T',T,'nEligible',nElig,'nAll',nAll,'nDep',nDep);
fprintf(['\n Read: denominator is the ELIGIBLE cohort (UEs that hand over clean), printed above. EARLIER and\n'...
    ' UNNECESSARY are separate; UNNECESSARY uses a quantitative usability threshold at two levels (app 0 dB and\n'...
    ' RLM Qout). The gap between EARLIER and UNNECESSARY is the share of early triggers where the NR link was\n'...
    ' actually still fine. 12 deployments give trustworthy cluster CIs. Saved EXP49.\n']);
end

% ===== helpers ===========================================================
function pr(name,grp,nBoot,val), [m,lo,hi]=hb(grp,nBoot); fprintf(['  ' name ' : %5.1f%% [%.1f, %.1f]\n'], val, 100*m,100*lo,100*hi); end
function r=rate(grp), p=cell2mat(cellfun(@(x)x(:),grp(:),'uni',0)); p=p(isfinite(p)); if isempty(p), r=NaN; else, r=100*mean(p); end, end
function m=gm(c), p=cell2mat(cellfun(@(x)x(:),c(:),'uni',0)); p=p(isfinite(p)); if isempty(p), m=NaN; else, m=mean(p); end, end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3);                                 % serving: continuous 40 ms
[mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly);   % gap RAW LTE neighbour, then
gn=l3_gapfilt(mg,sm,0.242);                             % filter at the 80 ms gap cadence (fc=4)
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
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
