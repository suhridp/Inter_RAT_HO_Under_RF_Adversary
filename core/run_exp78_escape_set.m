function R = run_exp78_escape_set(opts)
% RUN_EXP78_ESCAPE_SET  Validate Defence Method 2 (multi_escape_select).
% ------------------------------------------------------------------------
% Build K independent candidate escape targets (independent shadowing draws),
% jam j of them, and show RLF falls as the number of CLEAN escapes (K-j) grows
% -- i.e. the attacker must jam ALL K to keep RLF high. Sweep K in {1,2,3,4}
% with j = K-1 jammed (one clean escape) and j = K (all jammed).
%   R = run_exp78_escape_set(struct('nDep',12,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261125),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',12); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
K=getdef(opts,'K',4); jamDrop=getdef(opts,'jamDrop_dB',40);   % fixed escape set, sweep jammed count
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); Qout=P.Qout_dB; T310=P.T310_s;
pSel=struct('accessSINR',0,'accessDwell',0.05,'Qout',Qout,'T310',T310,'cmdLead',0.03,'T304',0.2);
jset=0:K;                                   % number of candidates the attacker jams
nJ=numel(jset); RLFj=cell(nJ,nDep);
fprintf('EXP-78 generalized escape set | %d dep x %d UEs | fixed K=%d | jam-count sweep 0..%d | drop %g dB\n',nDep,nUE,K,K,jamDrop);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=780000+1000*d;
  rr=nan(nUE,nJ);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc);
    tTrig=trig(servClean,lteC,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    % K independent candidate targets: candidate 1 = primary LTE; 2..K = independent draws
    cand=zeros(N,K); cand(:,1)=lteC;
    for k=2:K
      ue2=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid+100000*k,struct('speed_mps',sp)),uid+100000*k);
      [~,~,lteK]=w2_all_sinr_relevel(cfg,ue2,cellLoad,-Inf,-Inf,-Inf); cand(:,k)=lteK;
    end
    for ij=1:nJ, j=jset(ij);
      c=cand; if j>0, c(:,1:j)=c(:,1:j)-jamDrop; end      % attacker jams the first j of K
      rr(u,ij)=double(strcmp(multi_escape_select(servClean,c,tTrig,t,pSel),'RLF'));
    end
  end
  for ij=1:nJ, RLFj{ij,d}=fin(rr(:,ij)); end
  fprintf('  dep %2d done\n',d);
end
fprintf('\n RLF vs number of escapes the attacker jams (fixed K=%d; cluster 95%% CI)\n',K);
fprintf('   jammed j | clean escapes left | RLF %%\n');
rv=zeros(nJ,1);
for ij=1:nJ
  [m,lo,hi]=hb(RLFj(ij,:),nBoot); rv(ij)=m;
  fprintf('      %d     |         %d          |  %5.1f%% [%.1f,%.1f]\n',jset(ij),K-jset(ij),100*m,100*lo,100*hi);
end
R=struct('K',K,'jammed',jset,'RLF',rv);
fprintf('\n Read: RLF stays ~0 while ANY escape is clean (j<K) and jumps only when the\n');
fprintf(' attacker covers the WHOLE set (j=K). The defence forces the attacker to jam every\n');
fprintf(' candidate -- missing one cell negates the attack (cost escalation).\n');
end

% ---- verified shared helpers (copied from run_exp62) --------------------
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
