function R = run_exp58b_clean_tost(opts)
% RUN_EXP58B_CLEAN_TOST  Do-no-harm, proven by EQUIVALENCE (not a null test). Every arm and the
% full module must leave UN-ATTACKED handovers statistically equivalent to reactive.
% ------------------------------------------------------------------------
% A defence that quietly delays or drops legitimate handovers is worse than the attack. A1's
% confirmation, A3's hold, and A4's MTS are where that risk lives. Here (no attacker) we run
% {reactive, +A2, +A3, full} on the clean target and test equivalence to reactive with a
% TOST: the arm is EQUIVALENT iff the 90% cluster-bootstrap CI of (arm - reactive) lies entirely
% within the pre-registered margin. A non-significant difference alone is NOT evidence.
%
% PRE-REGISTERED equivalence margins (declared before running, not fitted):
%     HO-delay : +- 20 ms     RLF rate : +- 5 pp     HO-success : +- 5 pp
%
%   R = run_exp58b_clean_tost(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
MARGIN_DELAY_ms=20; MARGIN_RLF_pp=5; MARGIN_SUCC_pp=5;         % PRE-REGISTERED
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20); speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',3000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
armSet={struct('A2',0,'A3',0),struct('A2',1,'A3',0),struct('A2',0,'A3',1),struct('A2',1,'A3',1)};
armName={'reactive','+A2','+A3','full'};
D=cell(4,nDep); S=cell(4,nDep); Rl=cell(4,nDep);                % per-dep per-UE: delay(ms)/success/RLF

fprintf('EXP-58b clean-mobility TOST (do-no-harm) | %d dep x %d UEs | NO attacker\n',nDep,nUE);
fprintf(' PRE-REGISTERED margins: HO-delay +-%d ms, RLF +-%d pp, success +-%d pp\n',MARGIN_DELAY_ms,MARGIN_RLF_pp,MARGIN_SUCC_pp);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=720000+1000*d;
  dd=nan(nUE,4); ss=nan(nUE,4); rr=nan(nUE,4);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    tSc=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    if ~isfinite(tSc), continue; end
    ix=find(t>=tSc,1,'first');
    fsN=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
    Th1r=fsN(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6;
    tB2=b2t(fsN,gLr,Th1r,Th2r,Hys,avr,max(1,round(ttt/median(diff(t)))),t);
    for k=1:4
      HO=brahc_controller_v3(t,servClean,lteClean,tB2,P,[],armSet{k});       % clean single target
      succ=ismember(HO.outcome,{'SUCCESS','REDIRECT'});
      ss(u,k)=double(succ); if succ, dd(u,k)=1e3*(HO.t_complete-tB2); end
      rr(u,k)=rlfHO(HO,servClean,Qout,T310,t);
    end
  end
  for k=1:4, D{k,d}=fin(dd(:,k)); S{k,d}=fin(ss(:,k)); Rl{k,d}=fin(rr(:,k)); end
  fprintf('  dep %2d done\n',d);
end

fprintf('\n Clean-mobility outcomes and TOST equivalence vs reactive (90%% cluster-bootstrap CI of the difference)\n');
fprintf('  arm    | HO-delay ms        | success %%        | RLF %%          | equivalent?\n');
rows={};
for k=1:4
  [md,~,~]=hb(D(k,:),nBoot); [msu,~,~]=hb(S(k,:),nBoot); [mr,~,~]=hb(Rl(k,:),nBoot);
  dD=paired(D(k,:),D(1,:),nBoot); dS=paired(S(k,:),S(1,:),nBoot); dR=paired(Rl(k,:),Rl(1,:),nBoot);
  eqD=within(dD,MARGIN_DELAY_ms); eqS=within(dS,MARGIN_SUCC_pp/100); eqR=within(dR,MARGIN_RLF_pp/100);
  eq = (k==1) || (eqD&&eqS&&eqR);
  fprintf('  %-6s | %6.1f (d %+5.1f) | %5.1f (d%+4.1f) | %5.1f (d%+4.1f) | %s\n', armName{k}, ...
      md, dD.m, 100*msu, 100*dS.m, 100*mr, 100*dR.m, tern(eq,'YES',sprintf('NO [%s%s%s]',bad(eqD,'delay '),bad(eqS,'succ '),bad(eqR,'rlf '))));
  rows(end+1,:)={armName{k},md,dD.m,dD.lo,dD.hi,100*msu,100*dS.m,100*mr,100*dR.m,double(eq)}; %#ok<AGROW>
end
writetable(cell2table(rows,'VariableNames',{'arm','delay_ms','d_delay_ms','d_delay_lo','d_delay_hi','success_pct','d_success_pp','rlf_pct','d_rlf_pp','equivalent'}), ...
    fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts','EXP58b_clean_tost.csv'));
R=struct('rows',{rows});
fprintf(['\n Read: an arm is EQUIVALENT only if the 90%% CI of every (arm - reactive) difference sits inside its\n'...
    ' pre-registered margin. A ''NO'' names which metric broke. If +A3/full pass, the hold logic does not harm clean\n'...
    ' mobility; if +A3 widens HO-delay past 20 ms, that is the measured cost to report. Saved EXP58b.\n']);
end

% ===== helpers ===========================================================
function d=paired(A,B,nBoot)     % per-deployment mean(A)-mean(B), cluster bootstrap 90% CI (TOST)
A=A(:); B=B(:); keep=~cellfun(@isempty,A)&~cellfun(@isempty,B); A=A(keep); B=B(keep); Dn=numel(A);
if Dn<2, d=struct('m',NaN,'lo',NaN,'hi',NaN); return; end
dd=zeros(Dn,1); for k=1:Dn, dd(k)=mean(A{k}(:))-mean(B{k}(:)); end
m=mean(dd); bs=zeros(nBoot,1); for b=1:nBoot, rs=randi(Dn,Dn,1); bs(b)=mean(dd(rs)); end
q=quantile(bs,[.05 .95]); d=struct('m',m,'lo',q(1),'hi',q(2));     % 90% CI for TOST at alpha=0.05
end
function tf=within(d,margin), tf=isfinite(d.lo)&&d.lo>=-margin&&d.hi<=margin; end
function s=bad(ok,lbl), if ok, s=''; else, s=lbl; end, end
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
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); Dn=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if Dn<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(Dn,Dn,1); vals=[]; for d=rs.', g=grp{d}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function s=tern(c,a,b), if c, s=a; else, s=b; end, end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
