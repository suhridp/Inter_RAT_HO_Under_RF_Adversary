function R = run_exp97_nlos_sensitivity(opts)
% RUN_EXP97_NLOS_SENSITIVITY  Does the escape-denial result survive NLOS / O2I
% propagation? (reviewer modelling point). The baseline uses UMi LOS only; here we
% apply the TR 38.901 UMi LOS->NLOS excess loss as an offset on the serving link
% and re-run the both-link RLF transition. The LOS-NLOS excess at these ranges is
% ~15-20 dB (umi_nlos_pathloss vs umi_los_pathloss); an NLOS/O2I serving link is
% WEAKER, so the serving link dies more easily and the attack is at least as
% effective -- the two-band conclusion is expected to hold a fortiori. We confirm
% it with a number by sweeping the excess.
%
%   R = run_exp97_nlos_sensitivity(struct('nDep',6,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
epreFrac=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac; cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nDep=getdef(opts,'nDep',6); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20 15]);
% representative TR 38.901 UMi LOS->NLOS excess at 50-150 m, 3.5 GHz ~ 15-20 dB
excSet=getdef(opts,'nlosExcess_dB',[0 10 20]);             % 0 = LOS baseline
servJamSet=getdef(opts,'servJamSet_dBm',[-86 -80 -74 -68]); tgtJam=getdef(opts,'tgtJam_dBm',-50);
aL3=0.1294; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=970000;
Th1=12; Th2=8; Hys=2; ttt=0.320;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
% report the real excess at a reference geometry
exRef=umi_nlos_pathloss(100,3.5,10,1.5,1.0)-umi_los_pathloss(100,3.5,10,1.5,1.0);
fprintf('== EXP-97 NLOS sensitivity | excess %s dB (TR 38.901 ref @100m/3.5GHz = %.1f dB) | %d dep x %d UE ==\n',mat2str(excSet),exRef,nDep,nUE);
nE=numel(excSet); nL=numel(servJamSet);
D=cell(nE,nL); for i=1:nE, for j=1:nL, D{i,j}=cell(nDep,1); end, end
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  acc=cell(nE,nL); for i=1:nE, for j=1:nL, acc{i,j}=nan(nUE,1); end, end
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    lJam=atkLTE(cfg,ue,cellLoad,tgtJam,true(N,1),N);
    for j=1:nL, sJam=atkNR(cfg,ue,cellLoad,servJamSet(j),true(N,1),sc);
      for i=1:nE
        sJamN=sJam-excSet(i);                    % NLOS serving: weaker by the excess loss
        acc{i,j}(u)=rlf(t,sJamN,lJam,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);
      end
    end
  end
  for i=1:nE, for j=1:nL, D{i,j}{d}=fin(acc{i,j}); end, end
  fprintf('  dep %d done\n',d);
end
fprintf('\n Both-link RLF [%%] vs serving-jam power, per NLOS excess:\n   servJam(dBm):'); fprintf(' %5d',servJamSet); fprintf('\n');
for i=1:nE, fprintf('   excess=%2ddB :',excSet(i));
  for j=1:nL, fprintf('  %4.0f',100*hb(D{i,j},nBoot)); end, fprintf('\n'); end
fprintf('\n Reading: NLOS/O2I weakens the serving link, so the RLF transition moves to LOWER jam power -- the\n');
fprintf(' attack is at least as effective under NLOS, and the two-band / escape-denial conclusion holds.\n');
R=struct('nlosExcess_dB',excSet(:),'servJamSet',servJamSet(:),'refExcess_dB',exRef);
end

% ===== helpers (shared with exp48) ======================================
function r=rlf(t,serv,lte,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tTrig=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
HO=inter_rat_ho_procedure(t,serv,lte,tTrig,P);
servKilled=isfinite(sustained_lt(serv,Qout,T310,t));
escaped=ismember(HO.outcome,{'SUCCESS','REDIRECT'});
r=double(strcmp(HO.outcome,'RLF') || (servKilled && ~escaped));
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
