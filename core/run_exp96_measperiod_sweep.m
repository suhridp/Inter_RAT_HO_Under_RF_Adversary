function R = run_exp96_measperiod_sweep(opts)
% RUN_EXP96_MEASPERIOD_SWEEP  Sensitivity of the result to the 200 ms nominal L3
% measurement period (reviewer modelling point). The nominal period sets the L3
% time constant (via l3_alpha_rel19), which governs how fast the gap-aged inter-
% RAT neighbour measurement responds -- i.e. the size of the target-side attack
% window. Unlike the B2 thresholds, it was not previously swept. Here we sweep it
% and re-run the both-link RLF transition.
%
%   R = run_exp96_measperiod_sweep(struct('nDep',6,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
epreFrac=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac; cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nDep=getdef(opts,'nDep',6); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20 15]);
TnomSet=getdef(opts,'Tnominal_s',[0.100 0.200 0.400]);     % nominal measurement period sweep
servJamSet=getdef(opts,'servJamSet_dBm',[-80 -74 -68 -62]); tgtJam=getdef(opts,'tgtJam_dBm',-50);
gapP=0.080; gapDly=0.006; Tserv=0.040; Tnbr=0.080; nBoot=getdef(opts,'nBoot',2000); idBase=960000;
Th1=12; Th2=8; Hys=2; ttt=0.320;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
nT=numel(TnomSet); nL=numel(servJamSet);
D=cell(nT,nL); for i=1:nT, for j=1:nL, D{i,j}=cell(nDep,1); end, end
fprintf('== EXP-96 measurement-period sweep | Tnom %s s | servJam %s dBm | %d dep x %d UE ==\n',mat2str(TnomSet),mat2str(servJamSet),nDep,nUE);
aTab=zeros(nT,2);
for i=1:nT, aTab(i,1)=l3_alpha_rel19(4,Tserv,TnomSet(i)); aTab(i,2)=l3_alpha_rel19(4,Tnbr,TnomSet(i)); end
fprintf(' derived L3 coefficients: '); for i=1:nT, fprintf('Tnom=%.0fms -> a_serv=%.3f a_nbr=%.3f | ',1000*TnomSet(i),aTab(i,1),aTab(i,2)); end; fprintf('\n');
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  acc=cell(nT,nL); for i=1:nT, for j=1:nL, acc{i,j}=nan(nUE,1); end, end
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    lJam=atkLTE(cfg,ue,cellLoad,tgtJam,true(N,1),N);
    for j=1:nL, sJam=atkNR(cfg,ue,cellLoad,servJamSet(j),true(N,1),sc);
      for i=1:nT
        acc{i,j}(u)=rlf(t,sJam,lJam,P,Qout,T310,aTab(i,1),aTab(i,2),gapP,gapDly,Th1,Th2,Hys,ttt);
      end
    end
  end
  for i=1:nT, for j=1:nL, D{i,j}{d}=fin(acc{i,j}); end, end
  fprintf('  dep %d done\n',d);
end
fprintf('\n Both-link RLF [%%] vs serving-jam power, per nominal period:\n   servJam(dBm):'); fprintf(' %5d',servJamSet); fprintf('\n');
Dm=zeros(nT,nL);
for i=1:nT, fprintf('   Tnom=%3.0fms :',1000*TnomSet(i));
  for j=1:nL, Dm(i,j)=100*hb(D{i,j},nBoot); fprintf('  %4.0f',Dm(i,j)); end, fprintf('\n'); end
maxSpread=max(max(Dm,[],1)-min(Dm,[],1));
fprintf('\n Max RLF spread across the 100-400 ms nominal-period range at any power: %.1f pp.\n',maxSpread);
fprintf(' Reading: the attack window scales with the nominal period; report the result across it (quoted at 200 ms).\n');
R=struct('Tnominal_s',TnomSet(:),'servJamSet',servJamSet(:),'a_coeffs',aTab,'RLF_both',Dm,'maxSpread_pp',maxSpread);
end

% ===== helpers (shared with exp48, aL3gap parameterised) ================
function r=rlf(t,serv,lte,P,Qout,T310,aL3,aL3gap,gapP,gapDly,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,aL3gap);
tTrig=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
HO=inter_rat_ho_procedure(t,serv,lte,tTrig,P);
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
escaped=ismember(HO.outcome,{'SUCCESS','REDIRECT'});
r=double(strcmp(HO.outcome,'RLF') || (servKilled && ~escaped));
end
function F=l3_gapfilt(Mg,sm,a)
Mg=Mg(:); sm=logical(sm(:)); F=nan(numel(Mg),1); st=NaN;
for n=1:numel(Mg), if sm(n)&&isfinite(Mg(n)), if isnan(st), st=Mg(n); else, st=(1-a)*st+a*Mg(n); end, end, F(n)=st; end
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); Dn=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if Dn<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(Dn,Dn,1); vals=[]; for dd=rs.', g=grp{dd}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
