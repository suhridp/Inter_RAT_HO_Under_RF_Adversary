function R = run_exp77_coordinated_detector(opts)
% RUN_EXP77_COORDINATED_DETECTOR  Validate Defence Method 1 (coordinated_jam_detect).
% ------------------------------------------------------------------------
% Does the cross-UE detector separate a blind GLOBAL jammer (malice) from
% benign CONGESTION, where the per-UE monitor cannot? Two matched conditions
% per deployment, same UEs/trajectories:
%   JAM  : one GLOBAL on/off LTE-band schedule hits every UE's target together.
%   CONG : each UE gets an INDEPENDENT congestion drop with its own random
%          on/off -- same marginal per-UE collapse probability, no coordination.
% Report detection rate under JAM (should be high) and false-alarm rate under
% CONG (should be low). A per-UE detector cannot tell these apart; the cross-UE
% statistic can.
%   R = run_exp77_coordinated_detector(struct('nDep',12,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261125),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',12); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
jam=getdef(opts,'tgtJam_dBm',-45); congDrop=getdef(opts,'congDrop_dB',25);
dutyOn=getdef(opts,'dutyOn',0.5); period=getdef(opts,'periodSec',1.6);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t);
cellLoad=cfg.w2.loadActivityFloor*ones(nC,1); dt=median(diff(t));
dp=struct('healthyRSRP_dBm',getdef(opts,'healthyRSRP_dBm',-67), ...
          'collapseSINR_dB',getdef(opts,'collapseSINR_dB',3), ...
          'fracThresh',getdef(opts,'fracThresh',0.5),'winSec',0.32);

% one GLOBAL schedule per deployment (shared across UEs) vs per-UE independent
gmask = (mod(floor((0:N-1)'*dt/period),1) < dutyOn);  % placeholder; rebuilt per dep below
detJam=zeros(nDep,1); faCong=zeros(nDep,1);
fprintf('EXP-77 coordinated-jam detector | %d dep x %d UEs | global jam %g dBm vs congestion %g dB\n',nDep,nUE,jam,congDrop);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=770000+1000*d;
  ph=rand*period;                                   % one global phase for this deployment
  gon = (mod((0:N-1)'*dt + ph, period) < dutyOn*period);   % [N x 1] global ON mask
  Rj=nan(N,nUE); Sj=nan(N,nUE); Rc=nan(N,nUE); Sc=nan(N,nUE);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [~,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf);
    lteRSRP=ue.lteRSRP_dBm(:);
    % JAM: shared global on/off applied as an LTE-band jammer (same schedule all UEs)
    lteJam=atkLTE(cfg,ue,cellLoad,jam,gon,N);
    Rj(:,u)=lteRSRP; Sj(:,u)=lteJam;
    % CONG: independent per-UE random on/off, same duty, direct SINR drop (RSRP intact)
    cph=rand*period; con=(mod((0:N-1)'*dt + cph, period) < dutyOn*period);
    Rc(:,u)=lteRSRP; Sc(:,u)=lteC - congDrop*double(con);
  end
  oj=coordinated_jam_detect(Rj,Sj,t,dp); oc=coordinated_jam_detect(Rc,Sc,t,dp);
  detJam(d)=double(oj.detected); faCong(d)=double(oc.detected);
  fprintf('  dep %2d: JAM det=%d (peak %.2f, marg %.2f, thr %.2f) | CONG FA=%d (peak %.2f, marg %.2f, thr %.2f)\n',...
      d,detJam(d),oj.peakFrac,oj.marginal,oj.thr,faCong(d),oc.peakFrac,oc.marginal,oc.thr);
end
R=struct('detRateJam',mean(detJam),'falseAlarmCong',mean(faCong));
fprintf('\n Detection rate under GLOBAL JAM   : %.1f%%\n',100*R.detRateJam);
fprintf(' False-alarm rate under CONGESTION : %.1f%%\n',100*R.falseAlarmCong);
fprintf(' Read: a high JAM-detection with low CONG-false-alarm is the separation the\n');
fprintf(' per-UE monitor cannot achieve -- the detector keys on cross-UE synchrony,\n');
fprintf(' which only a blind GLOBAL emitter produces. Saved nothing (add writetable if needed).\n');
end

% ---- verified shared helpers (copied from run_exp62) --------------------
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
