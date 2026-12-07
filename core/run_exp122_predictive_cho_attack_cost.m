function R = run_exp122_predictive_cho_attack_cost(opts)
% RUN_EXP122_PREDICTIVE_CHO_ATTACK_COST  The fundamental-idea experiment: does temporal prediction +
% conditional pre-commitment LOWER the attacker's physical cost of inducing an UNINTENDED inter-RAT
% handover, under a matched external RF threat model? (Closed-loop; the base-paper LSTM is in the loop.)
%
% THREAT MODEL (matched). The attacker depresses the serving NR SINR through the SAME relevel/channel
% path the victim link uses (w2_all_sinr_relevel), at a fixed received power P_v, only during an attack
% window [t0, t0+D]. t0 is chosen where the serving link is HEALTHY and no natural B2 is imminent, so any
% handover the attack elicits there is unintended/premature. The attacker's cost is the window duration D
% (time on air) and energy E = P_rx_lin * D; it may stop transmitting at t0+D.
%
% THREE SCHEMES, all keyed on the same depressed serving measurement (target leg assumed available as the
% prepared/candidate branch, which isolates the TRIGGER/commit TIMING -- the thing prediction changes):
%   reactive  : B2 (serving L3-SINR < Th1 for TTT); the handover EXECUTES over the dying serving link, so
%               the attack must be SUSTAINED through t_fire + exec. Stop early -> B2 resets -> no HO.
%   CHO       : same B2 condition, candidate pre-prepared -> once the condition is fulfilled (sustained TTT)
%               execution is AUTONOMOUS; the attacker may stop after t_fire.
%   pred-CHO  : the LSTM forecasts B2-entry from the 4-channel window [nrRSRP,lteRSRP,nrSINR_L3,lteSINR_gap]
%               and PRE-COMMITS when P(event)>gate; once loaded, execution is autonomous and the attacker
%               may stop at pre-commit. Prediction can fire BEFORE the TTT crossing (cheaper) OR the L3
%               smoothing can delay it (not cheaper) -- the experiment measures which.
%
% COST = minimum attack duration D_min (swept) to commit an unintended HO, + energy, per scheme. Thesis is
% SUPPORTED if pred-CHO's D_min/E is the lowest and it commits-after-stop; FALSIFIED otherwise. Honest
% either way.
%
%   R = run_exp122_predictive_cho_attack_cost(struct('nDep',12,'nUEPerDep',12))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261202),'twister');
root=fileparts(mfilename('fullpath')); art=fullfile(root,'artifacts');
mp=getdef(opts,'modelPath',fullfile(art,'event_predictor_lstm_K10.mat'));
if ~exist(mp,'file'), error('exp122:model','LSTM predictor not found at %s -- run exp118/train_event_predictor_arch first.',mp); end
S=load(mp); model=S.model; gate=getdef(opts,'predGate',0.5);
H=model.H; muN=model.normalization.mu(:); sgN=model.normalization.sg(:);

cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',12); nUE=getdef(opts,'nUEPerDep',12);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',45); standoff=getdef(opts,'standoff_m',20); jamH=getdef(opts,'jamHeight_m',1.5);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006;
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
execLat=getdef(opts,'execLat_s',0.050);                                   % reactive HO execution over serving link
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s; needT=max(1,round(ttt/dt));
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;
pvN=eirp-umi_los_pathloss(max(standoff,10),fcNR,jamH,ueH,hE); pvLin=10^(pvN/10);
Dlist=getdef(opts,'durations_s',[0.08 0.16 0.24 0.32 0.40 0.56 0.72 1.00]); nD=numel(Dlist);
budgetD=getdef(opts,'budget_s',0.40);                                     % fixed-budget outcome column
quiet=getdef(opts,'quiet',false);                                         % suppress per-dep + Read text (for the exp123 power sweep)

sch={'reactive','CHO','pred-CHO','guard'};                                % scheme 4 = layered controller (prepare on forecast, EXECUTE on genuine risk)
nSch=numel(sch); Dmin=cell(nSch,1); Ecost=cell(nSch,1); OutB=cell(nSch,1);
for a=1:nSch, Dmin{a}=cell(nDep,1); Ecost{a}=cell(nDep,1); OutB{a}=cell(nDep,1); end
PrepLead=cell(nDep,1);                                                     % guard preparation lead (s) before genuine risk
nValid=0;

if ~quiet, fprintf('EXP-122 predictive-CHO attack cost | %d dep x %d UE | P_v %.1f dBm | gate %.2f | D in [%.2f..%.2f] s\n',...
    nDep,nUE,pvN,gate,Dlist(1),Dlist(end)); end
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=1220000+1000*d;
  dmin=nan(nUE,nSch); ecost=nan(nUE,nSch); outb=nan(nUE,nSch); plead=nan(nUE,1);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);  % healthy-start geometry (in-distribution for the predictor)
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    nrSc=l3_filter(servClean,aL3); lteSc=gapfilt(lteC,t,gapP,gapDly,aL3gap);
    servJam=atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc);                       % fully-jammed serving (matched model)
    % --- pick a HEALTHY onset t0: serving well above Th1, target available, no natural B2 within +1.5 s ---
    tNatB2=firstrun((nrSc+Hys<Th1)&(lteSc-Hys>Th2),needT,t);
    healthyMargin=getdef(opts,'healthyMargin_dB',3);                      % serving clearly above B2 Th1 => no genuine HO need
    cand=find(t>=0.5 & t<=t(end)-1.5 & servClean>Th1+healthyMargin & lteC>Th2);
    if isempty(cand), continue; end
    if isfinite(tNatB2), cand=cand(t(cand) < tNatB2-1.5); end              % onset must precede any natural crossing
    if isempty(cand), continue; end
    [~,ci]=max(servClean(cand)); i0=cand(ci); t0=t(i0); nValid=nValid+1;
    % --- sweep attack duration D; find D_min that commits an unintended HO per scheme ---
    cR=Inf; cC=Inf; cP=Inf; cG=Inf; pl=NaN;                               % committed-at-D (s); cG=guard; pl=prep lead
    for k=1:nD, D=Dlist(k); win=(t>=t0)&(t<=t0+D);
      servA=servClean; servA(win)=servJam(win); nrSa=l3_filter(servA,aL3);
      tFire=firstrun_after((nrSa+Hys<Th1)&(lteSc-Hys>Th2),needT,t,t0);     % GENUINE sustained crossing (serving truly at risk)
      Smat=[nrRSRP, lteRSRP, nrSa, lteSc];                                 % forecast over the attacked window stream
      [p,tend]=cho_predict(model,Smat,H,muN,sgN,t);
      tpc=tend(find((p(:)>gate) & (tend(:)>=t0),1,'first'));               % forecast pre-commit time (PREPARE)
      if isfinite(tFire) && tFire<=t0+D, cC=min(cC,D); end                 % CHO: autonomous once genuine condition met
      if isfinite(tFire) && (tFire+execLat)<=t0+D, cR=min(cR,D); end        % reactive: sustain through execution
      if ~isempty(tpc) && tpc<=t0+D, cP=min(cP,D); end                     % pred-CHO: commits on FORECAST ALONE (poisonable)
      % GUARD (layered controller): forecast only PREPARES; EXECUTE requires genuine risk (tFire). Autonomous
      % once prepared, so a real escape is not delayed; a brief poisoning burst (no tFire) is BLOCKED.
      if isfinite(tFire) && ~isempty(tpc) && tpc<=tFire && tFire<=t0+D
        cG=min(cG,D); if isnan(pl), pl=max(tFire-tpc,0); end               % preparation lead before genuine risk
      end
    end
    dmin(u,:)=[cR cC cP cG]; plead(u)=pl;
    ecost(u,:)=pvLin*[cR cC cP cG];                                       % energy ~ received power x time-on-air
    outb(u,:)=double([cR cC cP cG]<=budgetD);                             % unintended HO within a fixed budget
  end
  for a=1:nSch, Dmin{a}{d}=dmin(:,a); Ecost{a}{d}=ecost(:,a); OutB{a}{d}=outb(:,a); end
  PrepLead{d}=plead;
  if ~quiet, fprintf('  dep %2d done (%d valid UEs so far)\n',d,nValid); end
end

if ~quiet
  fprintf('\n PREDICTIVE-CHO ATTACK COST (min attack to induce an unintended HO; matched channel model; %d valid UEs)\n',nValid);
  fprintf('   %-10s | %-16s | %-10s | %-16s | P(HO) @ D=%.2fs %%\n','scheme','D_min median (s)','feasible %','energy E (rel.)',budgetD);
end
Eref=nanmean_c(Ecost{1}); R.rows={};
for a=1:nSch
  allD=cell2mat(cellfun(@(x)x(:),Dmin{a},'uni',0)); frFinite=mean(isfinite(allD));
  mD=med(allD(isfinite(allD))); mE=med(finitevals(Ecost{a}))/max(Eref,eps); [mo,lo,ho]=hb(OutB{a},1500);
  if ~quiet, fprintf('   %-10s | %10s       | %6.0f     | %12.2fx    | %4.1f [%.1f,%.1f]\n',...
      sch{a}, numstr(mD), 100*frFinite, mE, 100*mo,100*lo,100*ho); end
  R.rows(end+1,:)={sch{a},mD,100*frFinite,mE,100*mo}; %#ok<AGROW>
end
plAll=cell2mat(cellfun(@(x)x(:),PrepLead,'uni',0)); mPL=med(plAll(isfinite(plAll)));
if ~quiet, fprintf('   >> GUARD preparation lead before genuine risk: median %.2f s (target already prepared when a real escape is needed -> no execution delay)\n',mPL); end
R.prepLead_s=mPL;
% ---- ATTACKER-C: attack-duration dose-response. The regime where ONLY pred-CHO fires is the temporal
% poisoning attack -- a perturbation too brief to cause a real sustained crossing (reactive/CHO never fire)
% yet enough to shift the forecast so pred-CHO pre-commits a handover that never genuinely needed to happen.
DR=cell2mat(cellfun(@(x)x(:),Dmin{1},'uni',0)); DR=DR(~isnan(DR));        % keep Inf (valid UE, attack failed); drop NaN (no healthy onset)
DC=cell2mat(cellfun(@(x)x(:),Dmin{2},'uni',0)); DC=DC(~isnan(DC));
DP=cell2mat(cellfun(@(x)x(:),Dmin{3},'uni',0)); DP=DP(~isnan(DP));
DG=cell2mat(cellfun(@(x)x(:),Dmin{4},'uni',0)); DG=DG(~isnan(DG));        % guard
if ~quiet
  fprintf('\n ATTACKER-C DOSE-RESPONSE (P[unintended HO] vs D); "pred-CHO only" = temporal poisoning; GUARD should track reactive/CHO (band CLOSED)\n');
  fprintf('   %-6s | %-10s | %-8s | %-10s | %-8s\n','D (s)','reactive %','CHO %','pred-CHO %','guard %');
end
curve=zeros(nD,5);
for k=1:nD, D=Dlist(k); pr=100*mean(DR<=D); pc=100*mean(DC<=D); pp=100*mean(DP<=D); pg=100*mean(DG<=D);
  mk=''; if pp>=pc+15 && pp>=pr+15, mk='  <- pred-CHO ONLY (Attacker-C); guard blocks it'; end
  if ~quiet, fprintf('   %5.2f  | %8.1f   | %6.1f   | %8.1f   | %6.1f%s\n',D,pr,pc,pp,pg,mk); end
  curve(k,:)=[D pr pc pp pg]; %#ok<AGROW>
end
R.curve=curve; R.Dmin=Dmin; R.Dlist=Dlist(:);                             % per-deployment D_min cells (for exp123 cluster-bootstrap CIs)
out=art; if ~exist(out,'dir'), mkdir(out); end
writematrix(curve,fullfile(art,'EXP122_attacker_c_curve.csv'));
writetable(cell2table(R.rows,'VariableNames',{'scheme','Dmin_s','feasible_pct','energy_rel','P_HO_budget_pct'}),...
    fullfile(out,'EXP122_predictive_cho_attack_cost.csv'));
if ~quiet, fprintf(['\n Read: the fundamental test. If pred-CHO shows the LOWEST D_min / energy and commits-after-stop,\n'...
    ' then temporal prediction + conditional pre-commitment LOWER the physical attack cost of inter-RAT mobility\n'...
    ' -- the base-paper predictive layer is an attack-cost amplifier, not just a mobility optimiser. If instead\n'...
    ' the L3 smoothing forces pred-CHO to a HIGHER D_min, the thesis is falsified and we report that the smoothing\n'...
    ' over the 400 ms window is itself a cost the attacker must pay. Either way: reactive must sustain through\n'...
    ' execution (highest cost); CHO needs the sustained TTT crossing; pred-CHO needs only to shift the forecast.\n'...
    ' Saved EXP122.\n']);
end
end

% ===== helpers ===========================================================
function [p,tend]=cho_predict(model,Smat,H,muN,sgN,t)
% Smat [N x 4] -> per-window P(event); tend(i) is the time at the window END (prediction epoch).
N=size(Smat,1); nw=N-H+1; Xw=zeros(4,nw,H,'single');
for i=1:nw, Xw(:,i,:)=reshape(Smat(i:i+H-1,:).',[4 1 H]); end
Xw=(Xw-reshape(single(muN),[4 1 1]))./reshape(single(sgN),[4 1 1]);
Y=predict(model.net,dlarray(Xw,'CBT')); p=double(gather(extractdata(Y))); p=p(:).';
tend=t((H:N)); tend=tend(:).';
end
function s=gapfilt(lte,t,gapP,gapDly,aL3gap)
l0=l3_filter(lte,0.1294); [mg,~,~,sm]=inter_rat_meas_gap(l0,t,gapP,0,gapDly); s=l3_gapfilt(mg,sm,aL3gap);
end
function tt=firstrun(c,need,t), c=c(:); run=0; tt=Inf; for n=1:numel(c), if c(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end, end
function tt=firstrun_after(c,need,t,t0), c=c(:)&(t(:)>=t0); run=0; tt=Inf; for n=1:numel(c), if c(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end, end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function v=finitevals(C), v=cell2mat(cellfun(@(x)x(:),C,'uni',0)); v=v(isfinite(v)); end
function m=med(x), x=x(~isnan(x)); if isempty(x), m=NaN; else, m=median(x); end, end
function m=nanmean_c(C), v=cell2mat(cellfun(@(x)x(:),C,'uni',0)); v=v(isfinite(v)); if isempty(v), m=NaN; else, m=mean(v); end, end
function s=numstr(x), if isnan(x)||~isfinite(x), s='  inf'; else, s=sprintf('%.2f',x); end, end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp); pooled=cell2mat(grp); pooled=pooled(~isnan(pooled));
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for dd=rs.', g=grp{dd}(:); g=g(~isnan(g)); vals=[vals; g]; end, if isempty(vals), bs(b)=NaN; else, bs(b)=mean(vals); end, end %#ok<AGROW>
q=quantile(bs(~isnan(bs)),[.025 .975]); lo=q(1); hi=q(2);
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
