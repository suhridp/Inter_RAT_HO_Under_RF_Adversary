function R = run_exp100_realistic_headline(opts)
% RUN_EXP100_REALISTIC_HEADLINE  The one run the Tier-1 review demands: what does
% the REALISTIC, in-scope, two-band COORDINATED attacker actually achieve when the
% favourable corners are removed all at once?  Answers caveats B, C, D, E together.
% ------------------------------------------------------------------------
% Removes four simultaneous favourable corners of the exp48/exp71 headline:
%   (E) GEOMETRY  : non-monotone cell-edge Gauss-Markov roam (w2_edge_roam_trajectory)
%                   instead of straight-line monotone radial-outward -> no
%                   manufactured, guaranteed escape window; genuine edge SINR;
%                   some UEs recover and never need to escape.
%   (C) REGIME    : attack AND clean baseline reported in the SAME EPRE regime,
%                   for BOTH 10% (realistic equal-EPRE) and 1% (stress), so the
%                   "attack at 1% / clean floor at 10%" inconsistency is closed.
%   (B) ISOLATION : full A/B/C/D 2x2 (clean / serving-only / target-only / both)
%                   so the escape-denial contribution D-B is measured at the
%                   realistic operating point, not just the saturated one.
%   (D) ALIGNMENT : two schedules -- SUSTAINED (continuous, the loud upper bound)
%                   and BLIND-DUTY (on/off independent of the UE = the in-scope
%                   A0 temporal attacker that cannot see the escape window) --
%                   so "timing is the weapon" vs "loudness is the weapon" is
%                   decided by data, not slogan.
% Plus the defended arm (RA-BRAHC full A2/A3, multi-target) on the both-band attack,
% and the serving-SINR edge distribution so the geometry's realism is documented.
%
% Metrics (escape-denial RLF, RSRP-B2 canonical pipeline = exp71 escape row):
%   RLF(pop)  : over ALL UEs (a UE that never needs to escape = success = 0).
%               This is the NETWORK-level severity the paper should headline.
%   RLF(cond) : among UEs that actually reach an escape need (clean B2 crossing).
%               The conditional severity, comparable to the controlled-geometry runs.
%   escapeNeed: fraction of UEs that reach a crossing under this geometry.
%
%   R = run_exp100_realistic_headline(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261127),'twister');
cfg0=config_expo1();
cfg0.w2.b2ToLTE_SINR_dB=cfg0.mobility.b2.sinrThreshold1_dB; cfg0.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1);
if getdef(opts,'useAntennaPattern',false), cfg0.channel.useAntennaPattern=true; end  % tri-sector check: pass sectorsPerCell=3 + this
cfg0.measurement.l3Filter.enabled=false;

nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
servJam=getdef(opts,'servJam_dBm',-50); tgtJam=getdef(opts,'tgtJam_dBm',-50);   % strong coordinated two-band
epres=getdef(opts,'epreFrac',[0.10 0.01]);                                       % realistic, then 1% stress
dutyFrac=getdef(opts,'dutyFrac',0.5); dutyPeriod=getdef(opts,'dutyPeriod_s',1.0);% blind-duty schedule
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1000000);

Th1=cg(cfg0,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg0,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg0,{'mobility','hysteresis_dB'},2); ttt=cg(cfg0,{'mobility','ttt_s'},0.320);
t=cfg0.simTime.timeVector(:); N=numel(t); dt=cfg0.simTime.dt_s; needT=max(1,round(ttt/dt));
nC=cfg0.w2.numNRcells; cellLoad=cfg0.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg0,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
armsOff=struct('A2',0,'A3',0); armsFull=struct('A2',1,'A3',1);

schedN={'sustained','blind-duty'};
schedMask={true(N,1), (mod((0:N-1)'*dt,dutyPeriod)<dutyFrac*dutyPeriod)};
nReg=numel(epres); nSch=numel(schedMask);

fprintf('EXP-100 realistic headline | %d dep x %d UEs | servJam %g tgtJam %g dBm | edge-roam geometry\n',nDep,nUE,servJam,tgtJam);
fprintf('  regimes EPRE = [%s] | schedules = {%s} | duty %.0f%%/%.2fs\n', num2str(epres), strjoin(schedN,', '),100*dutyFrac,dutyPeriod);

% storage: cells{regime}{schedule}{arm} = per-dep cell of per-UE 0/1
nArm=5; armN={'A clean/clean','B serv-only','C tgt-only','D both (undef)','D+def (RA-BRAHC)'};
RLFp=cell(nReg,nSch,nArm); RLFc=cell(nReg,nSch,nArm);   % population / conditional
NEED=cell(nReg,1);                                       % escape-need per dep (geometry, regime-indep but EPRE shifts crossing)
EDGE=cell(nReg,1);                                       % per-UE min serving SINR (edge realism)
for ri=1:nReg, for si=1:nSch, for ai=1:nArm, RLFp{ri,si,ai}=cell(nDep,1); RLFc{ri,si,ai}=cell(nDep,1); end, end, NEED{ri}=cell(nDep,1); EDGE{ri}=cell(nDep,1); end

for ri=1:nReg
  cfg=cfg0; cfg.nr.referenceSignal.rsAllocationFraction=epres(ri); cfg.lte.referenceSignal.rsAllocationFraction=epres(ri);
  for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+10000*ri+1000*d;
    need_d=nan(nUE,1); edge_d=nan(nUE,1);
    accP=nan(nUE,nSch,nArm); accC=nan(nUE,nSch,nArm);
    for u=1:nUE, uid=off+u;
      ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
      [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
      servClean=nrC(:,sc); lteClean=lteC; edge_d(u)=min(servClean);
      nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
      tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
      needsEscape=isfinite(tClean); need_d(u)=double(needsEscape);
      % RSRP-B2 foundation (F0): thresholds pinned at the clean crossing, as exp71
      fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
      if needsEscape, ix=find(t>=tClean,1,'first'); Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6; tB2=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t); else, tB2=Inf; end
      for si=1:nSch, M=schedMask{si};
        servJ=atkNR(cfg,ue,cellLoad,servJam,M,sc); lteJ=atkLTE(cfg,ue,cellLoad,tgtJam,M,N);
        rA   =rlfHO(brahc_controller_v3(t,servClean,lteClean,tB2,P,[],armsOff ),servClean,Qout,T310,t);  % clean/clean
        rB   =rlfHO(brahc_controller_v3(t,servJ,    lteClean,tB2,P,[],armsOff ),servJ,    Qout,T310,t);  % serving-only
        rC   =rlfHO(brahc_controller_v3(t,servClean,lteJ,    tB2,P,[],armsOff ),servClean,Qout,T310,t);  % target-only
        rD   =rlfHO(brahc_controller_v3(t,servJ,    lteJ,    tB2,P,[],armsOff ),servJ,    Qout,T310,t);  % both, undefended
        rDdef=rlfHO(brahc_controller_v3(t,servJ,  [lteJ,lteClean],tB2,P,[],armsFull),servJ,Qout,T310,t); % both, RA-BRAHC multi-target
        rr=[rA rB rC rD rDdef];
        for ai=1:nArm, accP(u,si,ai)=rr(ai); if needsEscape, accC(u,si,ai)=rr(ai); end, end
      end
    end
    NEED{ri}{d}=need_d(isfinite(need_d)); EDGE{ri}{d}=edge_d(isfinite(edge_d));
    for si=1:nSch, for ai=1:nArm
      cp=accP(:,si,ai); RLFp{ri,si,ai}{d}=cp(isfinite(cp));
      cc=accC(:,si,ai); RLFc{ri,si,ai}{d}=cc(isfinite(cc));
    end, end
    fprintf('  reg %d (EPRE %.0f%%) dep %2d (%4.1f m/s) done\n',ri,100*epres(ri),d,sp);
  end
end

% ---- geometry realism (serving-SINR edge tail) --------------------------
fprintf('\n GEOMETRY REALISM (min serving SINR per UE, edge-roam vs controlled-radial exp95)\n');
for ri=1:nReg
  e=cell2mat(EDGE{ri}); qe=quantile(e,[.05 .95]); mn=median(e); lo=qe(1); hi=qe(2);
  nn=cell2mat(NEED{ri});
  fprintf('  EPRE %4.0f%% : serving-SINR median %+5.1f dB  5th pct %+5.1f dB  95th %+5.1f dB | escape-need %4.1f%% of UEs\n',...
      100*epres(ri),mn,lo,hi,100*mean(nn));
end

% ---- headline table -----------------------------------------------------
for ri=1:nReg
  fprintf('\n==== EPRE %.0f%%  (escape-denial RLF %%, cluster 95%% CI) ====\n',100*epres(ri));
  for si=1:nSch
    fprintf(' schedule: %-11s |  RLF over ALL UEs (population)      |  RLF among crossers (conditional)\n',schedN{si});
    for ai=1:nArm
      [mp,lp,hp]=hb(RLFp{ri,si,ai},nBoot); [mc,lc,hc]=hb(RLFc{ri,si,ai},nBoot);
      fprintf('   %-18s : %5.1f [%.1f,%.1f]              %5.1f [%.1f,%.1f]\n',armN{ai},100*mp,100*lp,100*hp,100*mc,100*lc,100*hc);
    end
    [mb,lb,hbd]=hb(RLFp{ri,si,2},nBoot); [md,ld,hd]=hb(RLFp{ri,si,4},nBoot);
    [mdef,~,~]=hb(RLFp{ri,si,5},nBoot);
    fprintf('   -> escape-denial D-B (both minus serving-only): %+.1f pp (population)\n',100*(md-mb));
    if ld>hbd, fprintf('      target interference MATTERS here (D CI %.1f > B CI %.1f)\n',100*ld,100*hbd);
    else,      fprintf('      serving-only already explains it here (CIs overlap) -- escape-denial NOT isolated at this corner\n'); end
    fprintf('      defence closes: D %.1f%% -> D+def %.1f%% (%+.1f pp)\n',100*md,100*mdef,100*(mdef-md));
  end
end

% ---- persist ------------------------------------------------------------
rows={};
for ri=1:nReg, for si=1:nSch, for ai=1:nArm
  [mp,lp,hp]=hb(RLFp{ri,si,ai},nBoot);
  rows(end+1,:)={epres(ri),schedN{si},armN{ai},100*mp,100*lp,100*hp}; %#ok<AGROW>
end, end, end
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'epreFrac','schedule','arm','rlf_pct','lo','hi'}),fullfile(out,'EXP100_realistic_headline.csv'));
R=struct('rows',{rows},'nDep',nDep,'nUE',nUE);
fprintf(['\n Read: this is the realistic in-scope headline. Compare the 10%% population RLF for D (both, undefended)\n'...
    ' against exp48/exp71 (1%% EPRE, monotone geometry). If 10%%-D(sustained) stays high -> the loud two-band\n'...
    ' attack denies escape for real (claim survives, reframed per caveat D). If 10%%-D(blind-duty) is low while\n'...
    ' sustained is high -> loudness, not alignment, is the lever (invert the slogan). D-B isolates the\n'...
    ' escape-denial contribution at the realistic corner. Saved EXP100.\n']);
end

% ===== helpers ===========================================================
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=b2t(Ms,Mn,Th1,Th2,Hys,av,need,t)
Ms=Ms(:); Mn=Mn(:); av=logical(av(:)); entry=(Ms+Hys<Th1)&(Mn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function r=rlfHO(HO,serv,Qout,T310,t)
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
r=double(strcmp(HO.outcome,'RLF') || (~ismember(HO.outcome,{'SUCCESS','REDIRECT'}) && servKilled));
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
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
