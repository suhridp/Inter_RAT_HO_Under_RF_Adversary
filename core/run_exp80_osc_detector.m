function R = run_exp80_osc_detector(opts)
% RUN_EXP80_OSC_DETECTOR  Validate Defence Method 4 (osc_history_return).
% ------------------------------------------------------------------------
% Compare the oscillation-history return gate against a fixed-MTS return on two
% matched scenarios, same UEs:
%   ATTACK : blind two-band alternating jammer on a boundary trajectory (the
%            exp50 pump) -> measures attack-induced strict ping-pong.
%   CLEAN  : single legitimate NR->LTE->NR excursion (NR dips then recovers once)
%            -> measures the legitimate-return delay cost.
% A good defence drives attack cycles down WITHOUT adding clean-return delay
% (the osc gate escalates MTS only after it has already seen oscillation).
%   R = run_exp80_osc_detector(struct('nDep',10,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261125),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',10); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[3 3 3 3 3]);          % slow boundary UEs (ping-pong regime)
phase=getdef(opts,'phaseSec',1.6); jam=getdef(opts,'jam_dBm',-45);
t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t)); nC=cfg.w2.numNRcells;
cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
base=struct('t',t,'aL3',0.1294,'gapP',0.080,'gapDly',0.006, ...
  'Th1',cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12),'Th2',cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8), ...
  'Hys',cg(cfg,{'mobility','hysteresis_dB'},2),'ttt',cg(cfg,{'mobility','ttt_s'},0.320), ...
  'MTS',1.0,'MTSesc',getdef(opts,'MTSesc',3.0),'oscK',getdef(opts,'oscK',2),'oscWin',getdef(opts,'oscWin',6.0), ...
  'accessSINR',0,'accessDwell',0.05,'cmdLead',0.03,'T304',0.2,'T_PP',5.0);
ppFix=cell(nDep,1); ppOsc=cell(nDep,1); dFix=cell(nDep,1); dOsc=cell(nDep,1);
fprintf('EXP-80 oscillation-history return gate | %d dep x %d UEs | alt phase %.1fs jam %g dBm\n',nDep,nUE,phase,jam);
gon=(mod((0:N-1)'*dt,2*phase) < phase);                 % phase A (jam NR) / phase B (jam LTE)
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=800000+1000*d;
  pf=nan(nUE,1); po=nan(nUE,1); df=[]; do=[];
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_boundary_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    nrClean=nrC(:,sc); lteClean=lteC;
    % ATTACK: alternating two-band pump (jam NR in phase A, jam LTE in phase B)
    nrAtk =atkNR (cfg,ue,cellLoad,jam, gon,  sc);
    lteAtk=atkLTE(cfg,ue,cellLoad,jam,~gon,  N);
    rf=osc_history_return(nrAtk,lteAtk,setfield(base,'policy','fixed')); %#ok<SFLD>
    ro=osc_history_return(nrAtk,lteAtk,setfield(base,'policy','osc'));   %#ok<SFLD>
    pf(u)=rf.nStrictPP; po(u)=ro.nStrictPP;
    % CLEAN: a single NR dip-then-recover excursion (no attack) -> return-delay cost
    dip = max(0, 12 - 10*abs((t-mean(t))/ (0.25*(t(end)-t(1)))) );  % transient NR notch
    nrCln = nrClean - dip; nrCln = min(nrCln, nrClean);
    cf=osc_history_return(nrCln,lteClean,setfield(base,'policy','fixed')); %#ok<SFLD>
    co=osc_history_return(nrCln,lteClean,setfield(base,'policy','osc'));   %#ok<SFLD>
    if ~isempty(cf.retDelays), df(end+1)=cf.retDelays(1); end %#ok<AGROW>
    if ~isempty(co.retDelays), do(end+1)=co.retDelays(1); end %#ok<AGROW>
  end
  ppFix{d}=fin(pf); ppOsc{d}=fin(po); dFix{d}=fin(df(:)); dOsc{d}=fin(do(:));
  fprintf('  dep %2d done\n',d);
end
[mF,lF,hF]=hb(ppFix,2000); [mO,lO,hO]=hb(ppOsc,2000);
[dmF]=hb(dFix,2000); [dmO]=hb(dOsc,2000);
fprintf('\n Attack strict ping-pong (cyc/UE, cluster 95%% CI):\n');
fprintf('   fixed MTS : %.2f [%.2f,%.2f]\n',mF,lF,hF);
fprintf('   osc gate  : %.2f [%.2f,%.2f]\n',mO,lO,hO);
fprintf(' Clean legitimate-return delay (s, mean): fixed %.3f | osc %.3f\n',dmF,dmO);
R=struct('ppFix',mF,'ppOsc',mO,'delayFix',dmF,'delayOsc',dmO);
fprintf('\n Read: osc gate should cut attack cycles well below fixed MTS while leaving the\n');
fprintf(' single clean-return delay essentially unchanged (penalty applies only after it has\n');
fprintf(' already observed oscillation).\n');
end

% ---- verified shared helpers -------------------------------------------
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); Dn=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if Dn<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(Dn,Dn,1); vals=[]; for d=rs.', g=grp{d}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
