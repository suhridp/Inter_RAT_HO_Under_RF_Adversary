function R = run_exp89_threshold_surface(opts)
% RUN_EXP89_THRESHOLD_SURFACE  Is the attack result a property of the attack, or an
% artefact of one hand-picked B2 threshold pair? (reviewer caveat #7). Operational
% 5G B2 thresholds are operator-configured and diverse (Ghoshal et al. 2025), so a
% single (Th1,Th2) point is not defensible. We sweep the serving-worse threshold
% Th1 and the neighbour-better threshold Th2 (and optionally Hys, TTT) over an
% operator-plausible grid and report the escape-denial RLF SURFACE: for each cell
% of the grid, the both-link RLF (D) and the escape-denial effect (D - B). If the
% effect is positive across the grid, the two-band result is a property of the
% attack, not of the operating point.
%
% EFFICIENCY: the SINR traces do not depend on the thresholds, so we build each
% UE's four traces (clean/jammed x serving/target) ONCE and score every grid
% point on them -- a full surface at roughly the cost of one 2x2.
%
%   R = run_exp89_threshold_surface(struct('nDep',6,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
epreFrac=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac; cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nDep=getdef(opts,'nDep',6); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20 15]);
% Operate in the SENSITIVE regime: a PARTIAL serving jam so RLF is threshold-
% dependent (at full -50 dBm the 2x2 saturates to B=0/D=100 and the surface is
% trivially flat). If the printed surface is still all 100 or all 0, nudge
% servJam_dBm toward the exp90 transition knee.
servJam=getdef(opts,'servJam_dBm',-78); tgtJam=getdef(opts,'tgtJam_dBm',-50);
Th1set=getdef(opts,'Th1set',[10 12 14]); Th2set=getdef(opts,'Th2set',[6 8 10]);
Hys=getdef(opts,'Hys_dB',2); ttt=getdef(opts,'ttt_s',0.320);
aL3=0.1294; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=890000;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
n1=numel(Th1set); n2=numel(Th2set);
% per grid point, per condition: cell{dep} of per-UE 0/1
Bc=cell(n1,n2); Dc=cell(n1,n2);
for i=1:n1, for j=1:n2, Bc{i,j}=cell(nDep,1); Dc{i,j}=cell(nDep,1); end, end
fprintf('== EXP-89 threshold surface | Th1 %s x Th2 %s | %d dep x %d UE | EPRE %.0f%% ==\n',...
    mat2str(Th1set),mat2str(Th2set),nDep,nUE,100*epreFrac);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  bAcc=cell(n1,n2); dAcc=cell(n1,n2); for i=1:n1, for j=1:n2, bAcc{i,j}=nan(nUE,1); dAcc{i,j}=nan(nUE,1); end, end
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC;
    sJam=atkNR(cfg,ue,cellLoad,servJam,true(N,1),sc);
    lJam=atkLTE(cfg,ue,cellLoad,tgtJam,true(N,1),N);
    for i=1:n1, for j=1:n2
      bAcc{i,j}(u)=rlf(t,sJam,lteClean,P,Qout,T310,aL3,gapP,gapDly,Th1set(i),Th2set(j),Hys,ttt); % B jam/clean
      dAcc{i,j}(u)=rlf(t,sJam,lJam,    P,Qout,T310,aL3,gapP,gapDly,Th1set(i),Th2set(j),Hys,ttt); % D both
    end, end
  end
  for i=1:n1, for j=1:n2, Bc{i,j}{d}=fin(bAcc{i,j}); Dc{i,j}{d}=fin(dAcc{i,j}); end, end
  fprintf('  dep %d done\n',d);
end
% report surface
fprintf('\n Both-link RLF (D) surface [%% , cluster mean]:\n      Th2:'); fprintf('  %4d ',Th2set); fprintf('\n');
Dm=nan(n1,n2); Bm=nan(n1,n2); ED=nan(n1,n2); edLo=nan(n1,n2);
for i=1:n1
  fprintf('  Th1=%2d :',Th1set(i));
  for j=1:n2, Dm(i,j)=100*hb(Dc{i,j},nBoot); fprintf('  %4.0f ',Dm(i,j)); end
  fprintf('\n');
end
fprintf('\n Escape-denial effect (D - B) surface [pp, and 1-sided CI low]:\n      Th2:'); fprintf('  %4d ',Th2set); fprintf('\n');
allPos=true;
for i=1:n1
  fprintf('  Th1=%2d :',Th1set(i));
  for j=1:n2
    [mb,lb,hbB]=hb(Bc{i,j},nBoot); [md,ld,hd]=hb(Dc{i,j},nBoot);
    Bm(i,j)=100*mb; ED(i,j)=100*(md-mb); edLo(i,j)=100*(ld-hbB);  % conservative lower bound on D-B
    fprintf('  %+4.0f ',ED(i,j)); if ~(ld>hbB), allPos=false; end
  end
  fprintf('\n');
end
fprintf('\n VERDICT: escape-denial effect (D-B) positive with separated CIs at EVERY grid point: %s\n', tf(allPos));
if allPos, fprintf('  -> the two-band / escape-denial result is a property of the ATTACK, robust across the\n');
           fprintf('     operator-plausible threshold grid -- not an artefact of the (12,8) operating point.\n');
else,      fprintf('  -> at some thresholds the effect weakens; report the surface, not a single point.\n'); end
R=struct('Th1',Th1set(:),'Th2',Th2set(:),'RLF_both',Dm,'RLF_servOnly',Bm,'escapeDenial_pp',ED,'escapeDenial_ci_lo_pp',edLo,'allPositive',allPos);
end

% ===== helpers (shared with exp48) ======================================
function r=rlf(t,serv,lte,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt)
tTrig=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
HO=inter_rat_ho_procedure(t,serv,lte,tTrig,P);
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
escaped=ismember(HO.outcome,{'SUCCESS','REDIRECT'});
r=double(strcmp(HO.outcome,'RLF') || (servKilled && ~escaped));
end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for dd=rs.', g=grp{dd}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function s=tf(b), if b, s='YES'; else, s='NO'; end, end
