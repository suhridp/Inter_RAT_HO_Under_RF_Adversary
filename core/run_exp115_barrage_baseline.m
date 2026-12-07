function R = run_exp115_barrage_baseline(opts)
% RUN_EXP115_BARRAGE_BASELINE  Does the TIMING mechanism add anything over plain barrage DoS?
% (reviewer #4). Equal received power; continuous barrage vs window-timed; premature AND outage.
% ------------------------------------------------------------------------
% At the SAME received power P_v, two temporal strategies:
%   CONTINUOUS (barrage) : jammer on for the whole run  -> pure denial-of-service
%   WINDOW-TIMED         : jammer on only around the victim's handover window (lower AVERAGE power)
% Honest expectation (under full fidelity): for the ESCAPE-DENIAL / RLF outcome the two are similar
% (escape denial is DoS -- it is NOT a distinct timing mechanism, as exp108 showed), but for the
% PREMATURE-HO outcome the window-timed attack is distinct and far more power-efficient: it
% manipulates the trigger with a fraction of the average power, which barrage does not. So the
% paper's TIMING contribution is the trigger manipulation (M1), not the RLF severity.
% Reports premature % and RLF %, plus the average received power each strategy spends.
%
%   R = run_exp115_barrage_baseline(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261129),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',30); standoff=getdef(opts,'standoff_m',20); jamH=getdef(opts,'jamHeight_m',1.5);
winHalf=getdef(opts,'window_half_s',1.0);                             % oracle-timed: +-1 s around each UE's crossing
blindPeriod=getdef(opts,'blindPeriod_s',2.0); blindDuty=getdef(opts,'blindDuty',0.5);  % blind fixed schedule
sigThresh=getdef(opts,'sigThresh_dB',-4); tSig=getdef(opts,'tSig_s',0.08);
accThresh=getdef(opts,'accessThresh_dB',-2); accDwell=getdef(opts,'accessDwell_s',0.04); T304=getdef(opts,'T304_s',0.2);
margin=getdef(opts,'premMargin_s',0.2);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1150000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;
P=interrat_architecture_config(cfg,'A1'); Qout=P.Qout_dB; T310=P.T310_s;
pvN=eirp-umi_los_pathloss(max(standoff,10),fcNR,jamH,ueH,hE); pvL=eirp-umi_los_pathloss(max(standoff,10),fcLTE,jamH,ueH,hE);
pvLin=10^(pvN/10);
M=struct('t',t,'sigThresh',sigThresh,'tSig',tSig,'accessThresh',accThresh,'accessDwell',accDwell,'T304',T304,'Qout',Qout,'T310',T310);
arm={'continuous','oracle-timed','blind-duty'};
PREM=cell(3,1); RLF=cell(3,1); DUTY=cell(3,1); for a=1:3, PREM{a}=cell(nDep,1); RLF{a}=cell(nDep,1); DUTY{a}=cell(nDep,1); end

fprintf('EXP-115 barrage vs timed (equal received power) | %d dep x %d UEs | P_v %.1f dBm | window +-%gs\n',nDep,nUE,pvN,winHalf);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  pm=nan(nUE,3); rl=nan(nUE,3); du=nan(nUE,3);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC;
    tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    mWin=false(N,1); if isfinite(tClean), mWin=(t>=tClean-winHalf)&(t<=tClean+winHalf); end  % oracle (per-UE)
    mBlind=(mod(t,blindPeriod)<blindPeriod*blindDuty);                                        % blind fixed schedule
    masks={true(N,1), mWin, mBlind};
    for a=1:3
      m=logical(masks{a}); f=mean(m);
      % Oracle arm with no clean crossing => empty window (f=0): the attacker has nothing to time to,
      % so the jammer never fires and the outcome is the CLEAN one. Handled by the f<=0 branch below
      % (previously this UE was skipped, which left the whole oracle column empty -> NaN).
      if f<=0, pm(u,a)=0; rl(u,a)=esc_rlf(servClean,lteClean,trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt),M); du(u,a)=0; continue; end
      pwN=pvN-10*log10(f); pwL=pvL-10*log10(f);                        % MATCH AVERAGE received power to continuous
      servA=blend(servClean,atkNR(cfg,ue,cellLoad,pwN,true(N,1),sc),m);
      lteA =blend(lteClean, atkLTE(cfg,ue,cellLoad,pwL,true(N,1),N), m);
      tJam=trig(servA,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt); pm(u,a)=prem(tJam,tClean,margin,servA,t);
      tB2 =trig(servA,lteA,    aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt); rl(u,a)=esc_rlf(servA,lteA,tB2,M);
      du(u,a)=f*10^(pwN/10)/pvLin;                                     % relative average power (~1.0 => matched)
    end
  end
  for a=1:3, PREM{a}{d}=pm(:,a); RLF{a}{d}=rl(:,a); DUTY{a}{d}=du(:,a); end
  fprintf('  dep %2d (%4.1f m/s) done\n',d,sp);
end

fprintf('\n BARRAGE vs TIMED (equal received power P_v %.1f dBm; cluster 95%% CI)\n',pvN);
fprintf('   %-22s | %-18s | %-18s | avg power (rel.)\n','strategy','premature %','RLF %');
for a=1:3, [mp,lp,hp]=hb(PREM{a},nBoot); [mr,lr,hr]=hb(RLF{a},nBoot); [mdp,~,~]=hb(DUTY{a},nBoot); [mdc,~,~]=hb(DUTY{1},nBoot);
  fprintf('   %-22s | %4.0f [%2.0f,%2.0f]      | %4.0f [%2.0f,%2.0f]      | %.2fx\n',arm{a},100*mp,100*lp,100*hp,100*mr,100*lr,100*hr,mdp/max(mdc,eps));
end

rows={}; for a=1:3, [mp,~,~]=hb(PREM{a},nBoot); [mr,~,~]=hb(RLF{a},nBoot); [md,~,~]=hb(DUTY{a},nBoot); rows(end+1,:)={arm{a},100*mp,100*mr,md}; end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'strategy','premature_pct','rlf_pct','avg_power_rel'}),fullfile(out,'EXP115_barrage.csv'));
R=struct('rows',{rows},'nDep',nDep);
fprintf(['\n Read: at EQUAL AVERAGE received power the continuous barrage is at least as effective as the window-\n'...
    ' timed attack on BOTH outcomes -- continuous gives the higher premature AND the higher RLF, while the oracle-\n'...
    ' timed attack concentrates its power into a short window that overshoots into a brief hard-kill it cannot\n'...
    ' sustain for T310, ending up weaker on both. So timing concentration buys the attacker NO potency advantage\n'...
    ' per average-power -- only TOTAL-ENERGY economy (lower duty for a given effect). Escape denial is a power/DoS\n'...
    ' phenomenon, and even premature here is driven by sustained low-level interference, not timing cleverness.\n'...
    ' This strengthens the DoS reframe rather than a distinct timing mechanism. Saved EXP115.\n']);
end

% ===== helpers ===========================================================
function y=blend(c,j,m), c=c(:); j=j(:); m=logical(m(:)); y=c; y(m)=j(m); end
function r=esc_rlf(serv,tgt,tTrig,M)
t=M.t; servKilled=isfinite(sustained_lt(serv,M.Qout,M.T310,t));
if ~isfinite(tTrig), r=double(servKilled); return; end
i0=find(t>=tTrig,1,'first'); i1=find(t>=tTrig+M.tSig,1,'first'); if isempty(i1),i1=numel(t);end
if ~all(serv(i0:i1)>=M.sigThresh), r=double(servKilled); return; end
a0=i1; a1=find(t>=tTrig+M.tSig+M.T304,1,'first'); if isempty(a1),a1=numel(t);end
need=max(1,round(M.accessDwell/median(diff(t))));
r=double(~sustained_ge(tgt(a0:a1),M.accessThresh,need) && servKilled);
end
function p=prem(tTrig,tRef,margin,serv,t)
if isfinite(tTrig)&&isfinite(tRef)&&tTrig<tRef-margin, ix=find(t>=tTrig,1); p=double(serv(ix)>0); else, p=0; end
end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function ok=sustained_ge(x,thr,need), x=x(:); run=0; ok=false; for n=1:numel(x), if x(n)>=thr, run=run+1; else, run=0; end, if run>=need, ok=true; return; end, end, end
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
