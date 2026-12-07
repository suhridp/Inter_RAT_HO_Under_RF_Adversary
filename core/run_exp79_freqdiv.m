function R = run_exp79_freqdiv(opts)
% RUN_EXP79_FREQDIV  Validate Defence Method 3 (freqdiv_trigger).
% ------------------------------------------------------------------------
% Does a frequency-diverse trigger keep the escape available against a
% NARROWBAND target jammer, and does it (honestly) fail only when the attacker
% goes BROADBAND? For each UE under a persistent LTE-band jammer, compare the
% escape availability of a single-band trigger (center sub-band only) vs the
% frequency-diverse trigger (best of several sub-bands), sweeping the jammer's
% bandwidth. Metric: fraction of eligible UEs whose B2 escape still fires
% (target not suppressed). The jammer is centered on the LTE carrier.
%   R = run_exp79_freqdiv(struct('nDep',12,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261125),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',12); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
jam=getdef(opts,'tgtJam_dBm',-45);
bwSet=getdef(opts,'jamBW_MHz',[2 5 10 15 20]);    % jammer bandwidth, narrow -> carrier-wide
Mset=getdef(opts,'nSubBands',[2 3 4 6 8]);         % frequency-diversity ORDER
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006;
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
nB=numel(bwSet); nM=numel(Mset);
fireDiv=cell(nM,nB,nDep); fireSingle=cell(nB,nDep);
fprintf('EXP-79 frequency-diversity trigger | %d dep x %d UEs | jam %g dBm | BW %s MHz x sub-bands %s\n',...
    nDep,nUE,jam,mat2str(bwSet),mat2str(Mset));
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=790000+1000*d;
  fd=nan(nUE,nM,nB); fs=nan(nUE,nB);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    for ib=1:nB
      % single-band reference: one sub-band (the whole carrier measured as one)
      sb1=freqdiv_trigger(cfg,ue,jam,bwSet(ib)*1e6,true(N,1),2);
      mc=ceil(size(sb1,2)/2);
      fs(u,ib)=double(isfinite(sust_ge(sb1(:,mc),Th2,ttt,t)));   % centre band only
      for im=1:nM
        [~,sc2]=freqdiv_trigger(cfg,ue,jam,bwSet(ib)*1e6,true(N,1),Mset(im));
        fd(u,im,ib)=double(isfinite(sust_ge(sc2,Th2,ttt,t)));    % best of Mset(im) sub-bands
      end
    end
  end
  for ib=1:nB, fireSingle{ib,d}=fin(fs(:,ib)); for im=1:nM, fireDiv{im,ib,d}=fin(fd(:,im,ib)); end, end
  fprintf('  dep %2d done\n',d);
end
fprintf('\n Escape availability (%% UEs with viable target) -- rows = sub-band order M, cols = jammer BW (MHz)\n');
fprintf('   single-band reference:'); for ib=1:nB, fprintf(' %4.0f',100*mean(cell2mat(fireSingle(ib,:)'))); end; fprintf('  (BW %s)\n',mat2str(bwSet));
Grid=zeros(nM,nB);
for im=1:nM
  fprintf('   M=%d :',Mset(im));
  for ib=1:nB, v=mean(cell2mat(squeeze(fireDiv(im,ib,:)))); Grid(im,ib)=v; fprintf(' %4.0f',100*v); end
  fprintf('\n');
end
R=struct('bwMHz',bwSet,'nSubBands',Mset,'availGrid',Grid);
fprintf('\n Read: higher diversity order M keeps the escape available against a WIDER jammer;\n');
fprintf(' the attacker must widen its bandwidth (more power, more detectable) to beat more\n');
fprintf(' sub-bands. The frontier replaces the RSRP-invariance assumption with a cost-linked\n');
fprintf(' frequency-selectivity property.\n');
end

% ---- verified shared helpers -------------------------------------------
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function tt=sust_ge(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)>=thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
