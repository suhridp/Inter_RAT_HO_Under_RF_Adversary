function R = run_exp75_second_cell_geometry(opts)
% RUN_EXP75_SECOND_CELL_GEOMETRY  A realistic second LTE cell for the multi-target defence
% (critique #6): instead of exp63's abstract isolation axis, the alternate cell's jammer
% co-illumination AND shadow correlation are both derived from the inter-cell SEPARATION.
% ------------------------------------------------------------------------
% The alternate LTE cell sits a distance s from the primary (and the jammer, which is co-located
% with the attack on the primary). Two geometry-driven effects vary together with s [A, declared
% synthetic second cell on top of the env's primary LTE overlay]:
%   - jammer isolation  Delta(s) = 10 * n * log10(1 + s/d0)  dB  (UMi-like path-loss difference,
%     n = 3.0, d0 = 10 m): a nearby alternate is co-illuminated, a distant one is shielded;
%   - shadow correlation rho(s) = exp(-s / dcorr), dcorr = 50 m (UMi decorrelation): nearby cells
%     share shadowing, distant ones fade independently; alt shadow = rho*prim + sqrt(1-rho^2)*ind;
%   - a mild distance penalty on the alternate's mean RSRP (a farther cell is weaker).
% Sweep s and report full RA-BRAHC multi-target RLF. As s grows the alternate becomes a genuinely
% independent clean escape (RLF falls toward the exp63 clean-alternate floor); at small s it is
% co-illuminated and correlated (RLF ~ single-target). This grounds the §38 fragility in geometry.
%
%   R = run_exp75_second_cell_geometry(struct('nDep',16,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',16); nUE=getdef(opts,'nUEPerDep',25); speeds=[10 12.5 15 17.5 20];
tgtJam=getdef(opts,'tgtJam_dBm',-50); seps=getdef(opts,'separation_m',[10 25 50 100 200]);
plN=getdef(opts,'pathlossExp',3.0); d0=getdef(opts,'d0_m',10); dcorr=getdef(opts,'decorr_m',50);
shadowSig=getdef(opts,'shadowSigma_dB',6); distPenK=getdef(opts,'distPenalty',1.5);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',3000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t)); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s; B=struct();
needT=max(1,round(ttt/dt)); armsFull=struct('A2',1,'A3',1); nS=numel(seps); rlf=cell(nS,nDep); rRef=cell(nDep,1);

fprintf('EXP-75 realistic second-cell geometry | %d dep x %d UEs | separation sweep %s m | n=%g dcorr=%g m\n', ...
    nDep,nUE,mat2str(seps),plN,dcorr);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=750000+1000*d;
  rr=nan(nUE,nS); rref=nan(nUE,1);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    tSINR=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt); if ~isfinite(tSINR), continue; end
    ix=find(t>=tSINR,1,'first');
    fsR=l3_filter(nrRSRP,aL3); [gC,~,~,smC]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gC=l3_gapfilt(gC,smC,aL3gap);
    Th1r=fsR(ix)+Hys+1e-6; Th2r=gC(ix)-Hys-1e-6; tB2=b2t(fsR,gC,Th1r,Th2r,Hys,gapAv(lteRSRP,t,gapP,gapDly),needT,t);
    lteJam=atkLTE(cfg,ue,cellLoad,tgtJam,true(N,1),N);
    rref(u)=rlfHO(brahc_controller_v3(t,servClean,lteJam,tB2,P,B,armsFull),servClean,Qout,T310,t);  % single-target ref
    shPrim=shadowSig*randn; shInd=shadowSig*randn;
    for k=1:nS, s=seps(k);
      Delta=10*plN*log10(1+s/d0);                         % jammer isolation to the alternate (dB)
      rho=exp(-s/dcorr); shAlt=rho*shPrim+sqrt(1-rho^2)*shInd;   % correlated shadowing
      distPen=distPenK*10*log10(1+s/d0)/plN;              % mean RSRP penalty for a farther cell
      alt=atkLTE(cfg,ue,cellLoad,tgtJam-Delta,true(N,1),N)+shAlt-distPen;   % alternate SINR under reduced jam
      rr(u,k)=rlfHO(brahc_controller_v3(t,servClean,[lteJam, alt],tB2,P,B,armsFull),servClean,Qout,T310,t);
    end
  end
  for k=1:nS, rlf{k,d}=fin(rr(:,k)); end, rRef{d}=fin(rref);
  fprintf('  dep %2d done\n',d);
end

[mref,lref,href]=hb(rRef,nBoot);
fprintf('\n Multi-target RLF vs inter-cell separation (full RA-BRAHC; cluster 95%% CI)\n');
fprintf('  (single-target reference = %.1f%% [%.1f,%.1f])\n',100*mref,100*lref,100*href);
rows={};
for k=1:nS, [m,lo,hi]=hb(rlf(k,:),nBoot);
  Delta=10*plN*log10(1+seps(k)/d0); rho=exp(-seps(k)/dcorr);
  fprintf('   sep %4g m (iso %4.1f dB, rho %.2f) : RLF %5.1f%% [%.1f,%.1f]\n', seps(k),Delta,rho,100*m,100*lo,100*hi);
  rows(end+1,:)={seps(k),Delta,rho,100*m,100*lo,100*hi}; %#ok<AGROW>
end
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'separation_m','isolation_dB','shadow_rho','rlf_pct','lo','hi'}), ...
    fullfile(out,'EXP75_second_cell_geometry.csv'));
R=struct('rows',{rows},'singleRef',100*mref);
fprintf(['\n Read: a nearby alternate (small s) is co-illuminated AND shadow-correlated with the primary -> RLF ~\n'...
    ' single-target; a well-separated alternate (large s) is an independent clean escape -> RLF toward the exp63\n'...
    ' clean floor. The multi-target benefit requires genuine spatial separation, now shown from geometry not an\n'...
    ' abstract isolation axis. Report the separation at which the benefit appears. Saved EXP75.\n']);
end

% ===== helpers ===========================================================
function av=gapAv(x,t,gapP,gapDly), [~,av]=inter_rat_meas_gap(x(:),t,gapP,0,gapDly); end
function r=rlfHO(HO,serv,Qout,T310,t)
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
r=double(strcmp(HO.outcome,'RLF') || (~ismember(HO.outcome,{'SUCCESS','REDIRECT'}) && servKilled));
end
function tt=b2t(Ms,Mn,Th1,Th2,Hys,av,need,t)
Ms=Ms(:); Mn=Mn(:); av=logical(av(:)); entry=(Ms+Hys<Th1)&(Mn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for d=rs.', g=grp{d}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
