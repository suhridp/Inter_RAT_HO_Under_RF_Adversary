function R = run_exp95_geometry_cdf(opts)
% RUN_EXP95_GEOMETRY_CDF  Calibration against layout geometry (reviewer #7). The
% analytic harness checks constants against code; this instead reports the
% wideband serving-SINR distribution of the 19-cell layout so it can be compared
% to a 3GPP UMi reference CDF, and states the layout facts a reviewer asks for.
%
% Method: drop UEs across the cluster, collect the clean serving-cell SS-SINR over
% their trajectories (no attacker), and report the empirical CDF percentiles.
%
%   R = run_exp95_geometry_cdf(struct('nUE',400))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
% Validate the LAYOUT at equal-EPRE (10%), decoupled from the attack-severity EPRE lever:
% at the default 1% EPRE the whole CDF sits ~10 dB low purely by the EPRE assumption.
epreFrac=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac; cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nUE=getdef(opts,'nUE',400); speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
% --- layout facts (from w2_config) ---
fprintf('== EXP-95 geometry / SINR-CDF calibration ==\n');
fprintf(' LAYOUT FACTS:\n');
fprintf('   - NR cluster: %d-cell hex grid, ISD %g m, base height %g m\n', nC, def2(cfg,'w2','isd_m',200), def2(cfg,'lte','bsHeight_m',10));
fprintf('   - E-UTRA overlay: CO-SITED single macro at the cluster centroid [0 0]\n');
wrap=isfield(cfg.w2,'wrapShifts_m') && ~isempty(cfg.w2.wrapShifts_m);
fprintf('   - Wrap-around: %s (default off; optional via wrapShifts_m)\n', tf(wrap));
fprintf('   - Load model: mean-field activity coupling (inter-cell interference scales with per-cell load, floor %.2f)\n', def2(cfg,'w2','loadActivityFloor',0.1));
fprintf('   - Background interference: inter-cell (load-scaled); no separate background PSD\n');
fprintf('   - Shadowing: spatially-correlated log-normal (TR 38.901); inter-site corr default 0\n');
% --- collect serving SINR over UE drops ---
allS=[];
for u=1:nUE, sp=speeds(mod(u-1,numel(speeds))+1); uid=950000+u;
  ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
  [nrC,~,~]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf);
  servSINR=max(nrC,[],2);                 % best-serving SINR at each sample
  allS=[allS; servSINR(:)]; %#ok<AGROW>
  if mod(u,100)==0, fprintf('  %d/%d UEs\n',u,nUE); end
end
allS=allS(isfinite(allS));
pct=[1 5 10 25 50 75 90 95 99];
q=prctile_(allS,pct);
fprintf('\n Serving SS-SINR CDF over the 19-cell layout (%d samples):\n',numel(allS));
fprintf('   pct :'); fprintf(' %5d',pct); fprintf('\n   dB  :'); fprintf(' %5.1f',q); fprintf('\n');
fprintf('\n Reference check (at equal-EPRE %.0f%%): a TR 38.901 UMi dense layout typically gives a wideband SINR\n',100*epreFrac);
fprintf('  CDF with 5%%-ile ~ -3..0 dB, median ~ 6..12 dB, 95%%-ile ~ 20..28 dB. Compare the row above; a gross\n');
fprintf('  departure would indicate a layout/interference calibration issue. NB: at the attack-severity 1%% EPRE\n');
fprintf('  the whole CDF shifts ~10 dB lower (the EPRE lever), which is a consistency check in itself.\n');
R=struct('pct',pct(:),'sinr_dB',q(:),'nSamples',numel(allS),'mean_dB',mean(allS),'median_dB',median(allS));
end

% ===== helpers ==========================================================
function q=prctile_(x,p), x=sort(x(:)); n=numel(x); q=zeros(size(p));
for i=1:numel(p), idx=max(1,min(n,round(p(i)/100*n))); q(i)=x(idx); end, end
function v=def2(cfg,a,b,d), v=d; if isfield(cfg,a)&&isfield(cfg.(a),b)&&isnumeric(cfg.(a).(b)), v=cfg.(a).(b); end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function s=tf(b), if b, s='ON'; else, s='OFF'; end, end
