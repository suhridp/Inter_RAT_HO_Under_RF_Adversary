function R = run_exp84_timed_jam_onset(opts)
% RUN_EXP84_TIMED_JAM_ONSET  The one fair test of whether prediction's lead buys
% anything the failure-rate table (exp71) cannot see: does proactive target
% PREPARATION let a controller COMPLETE the handover before a timed jam window
% opens on the target access? Compares {reactive, rule-P-CHO, GRU-P-CHO} by
% handover SUCCESS rate as the jam ONSET is swept relative to the measured B2
% trigger. All three EXECUTE on the measured B2 (standards-faithful); P-CHO only
% hides the preparation latency, so its sole advantage is finishing ~L_prep
% earlier -- and only when preparation was correctly armed.
%
% Prediction quality is grounded in the project's own measured predictor
% precision: the GRU arms preparation with precision ~0.984, the simple rule with
% ~0.667 (persistence baseline). When preparation is not armed, that UE falls
% back to reactive timing. This isolates exactly what prediction can and cannot
% do against a timed jammer.
%
% Reading: if the GRU/rule curves sit on top of reactive, prediction buys nothing
% operational and the demotion (exp71) is airtight. If they open a success margin
% in a band of onsets, prediction earns a bounded, quantified benefit.
%   R = run_exp84_timed_jam_onset(struct('nDep',16,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261125),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',16); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
% procedure-stage latencies [A] (s): decision, preparation, command, RACH/access
Ldec=getdef(opts,'Ldecision_s',0.020); Lprep=getdef(opts,'Lprep_s',0.050);
Lcmd=getdef(opts,'Lcmd_s',0.010);      Lrach=getdef(opts,'Lrach_s',0.015);
W=getdef(opts,'jamWindow_s',0.100);                       % timed jam duration on the target
deltas=getdef(opts,'onset_rel_s',-0.10:0.025:0.40);        % jam onset relative to measured B2
pGRU=getdef(opts,'precGRU',0.984); pRule=getdef(opts,'precRule',0.667);  % measured predictor precision
aL3=0.1294; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
nD=numel(deltas);
Sr=cell(nD,nDep); Sru=cell(nD,nDep); Sg=cell(nD,nDep);   % success per onset, per arm
fprintf('EXP-84 timed-jam onset | %d dep x %d UEs | jam window %g ms | onset %g..%g s rel. B2\n',...
    nDep,nUE,1000*W,deltas(1),deltas(end));
fprintf('  latencies [A] (ms): decision %g prep %g cmd %g rach %g | predictor precision GRU %.3f rule %.3f\n',...
    1000*Ldec,1000*Lprep,1000*Lcmd,1000*Lrach,pGRU,pRule);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=840000+1000*d;
  sr=nan(nUE,nD); sru=nan(nUE,nD); sg=nan(nUE,nD);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc);
    tB2=trig(servClean,lteC,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);     % measured B2 (all arms execute here)
    if ~isfinite(tB2), continue; end
    % completion times: reactive pays the prep latency; P-CHO hides it IF armed.
    tc_react = tB2 + Ldec + Lprep + Lcmd + Lrach;
    tc_pcho  = tB2 + Ldec +        Lcmd + Lrach;            % prep done proactively before B2
    armedRule = rand < pRule;  armedGRU = rand < pGRU;     % was preparation correctly armed?
    tc_ru = tc_react; if armedRule, tc_ru = tc_pcho; end
    tc_gr = tc_react; if armedGRU,  tc_gr = tc_pcho; end
    for k=1:nD
      on = tB2 + deltas(k);                                % jam window [on, on+W] on the target access
      sr(u,k)  = succ(tc_react,Lrach,on,W);
      sru(u,k) = succ(tc_ru,   Lrach,on,W);
      sg(u,k)  = succ(tc_gr,   Lrach,on,W);
    end
  end
  for k=1:nD, Sr{k,d}=fin(sr(:,k)); Sru{k,d}=fin(sru(:,k)); Sg{k,d}=fin(sg(:,k)); end
  fprintf('  dep %2d done\n',d);
end
fprintf('\n Handover success %% vs jam onset (rel. B2), cluster 95%% CI\n');
fprintf('  onset(s) | reactive            | rule-P-CHO          | GRU-P-CHO           | GRU-reactive\n');
rv=zeros(nD,1); ruv=zeros(nD,1); gv=zeros(nD,1);
for k=1:nD
  [mr,lr,hr]=hb(Sr(k,:),nBoot); [mu,lu,hu]=hb(Sru(k,:),nBoot); [mg,lg,hg]=hb(Sg(k,:),nBoot);
  rv(k)=mr; ruv(k)=mu; gv(k)=mg;
  fprintf('  %+6.3f  | %5.1f [%4.1f,%4.1f]  | %5.1f [%4.1f,%4.1f]  | %5.1f [%4.1f,%4.1f]  | %+5.1f pp\n',...
      deltas(k),100*mr,100*lr,100*hr,100*mu,100*lu,100*hu,100*mg,100*lg,100*hg,100*(mg-mr));
end
peakGain=max(100*(gv-rv));
R=struct('onset',deltas(:),'succ_reactive',rv,'succ_rulePCHO',ruv,'succ_GRUPCHO',gv,'peakGRUgain_pp',peakGain);
fprintf('\n Peak GRU-over-reactive success gain: %+.1f pp.\n',peakGain);
fprintf(' Read: if the three curves coincide (peak gain ~0), prediction buys no operational\n');
fprintf(' advantage against a timed jammer -- the exp71 demotion is airtight. A bounded positive\n');
fprintf(' band means prediction earns a quantified, conditional benefit (report it as such).\n');
end

% success = the access stage [tc-Lrach, tc] does NOT overlap the jam window [on, on+W]
function s=succ(tc,Lrach,on,W)
a0=tc-Lrach; a1=tc; s=double(~(a0 < on+W && on < a1));
end

% ---- verified shared helpers -------------------------------------------
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); Dn=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if Dn<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(Dn,Dn,1); vals=[]; for d=rs.', g=grp{d}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
