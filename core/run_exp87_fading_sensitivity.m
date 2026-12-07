function R = run_exp87_fading_sensitivity(opts)
% RUN_EXP87_FADING_SENSITIVITY  Does the escape-denial RLF survive small-scale
% fading? (reviewer caveat #2). Tested in the SENSITIVE regime: we sweep the
% serving-jam power so the serving SINR transits through the Qout region (where
% RLF forms), and overlay per-link fast fading (Rician UMi-LOS K=6 dB, and the
% Rayleigh worst case) on the SINR BEFORE L3 filtering. Fading matters exactly
% here -- at saturation (full jam) RLF is pinned at 100% and nothing could move
% it. If the faded RLF-vs-power transition stays within the no-fading CI, fading
% changes variance, not the conclusion.
%
% Fading is a per-link channel property (same realization on a link's clean and
% jammed version; serving @3.5 GHz, target @1.8 GHz, independent). The generator
% averages the fast fading within each 40 ms measurement period (the measured RS
% power is a per-period average), so the Doppler is modelled, not aliased.
%
%   R = run_exp87_fading_sensitivity(struct('nDep',6,'nUEPerDep',30))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261126),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
epreFrac=getdef(opts,'epreFrac',0.10);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac; cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nDep=getdef(opts,'nDep',6); nUE=getdef(opts,'nUEPerDep',30);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20 15]);
servJamSet=getdef(opts,'servJamSet_dBm',[-80 -74 -68 -62 -56 -50]);  % transition sweep
tgtJam=getdef(opts,'tgtJam_dBm',-50);
aL3=0.1294; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',3000); idBase=870000;
fcNR=getdef(opts,'fcNR_Hz',3.5e9); fcLTE=getdef(opts,'fcLTE_Hz',1.8e9); Kric=getdef(opts,'K_dB',6);
Th1=12; Th2=8; Hys=2; ttt=0.320;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
chans={'none','rician','rayleigh'}; nCh=numel(chans); nL=numel(servJamSet);
D=cell(nL,nCh); for i=1:nL, for j=1:nCh, D{i,j}=cell(nDep,1); end, end
fprintf('== EXP-87 fading sensitivity (SENSITIVE regime) | servJam %s dBm | Rician K=%g + Rayleigh | %d dep x %d UE ==\n',...
    mat2str(servJamSet),Kric,nDep,nUE);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  acc=cell(nL,nCh); for i=1:nL, for j=1:nCh, acc{i,j}=nan(nUE,1); end, end
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    lJam=atkLTE(cfg,ue,cellLoad,tgtJam,true(N,1),N);
    % per-link fading realizations (reused across serving-jam levels)
    fR_s=fast_fading_overlay(t,sp,fcNR ,struct('K_dB',Kric,'seed',uid*2+1));
    fR_l=fast_fading_overlay(t,sp,fcLTE,struct('K_dB',Kric,'seed',uid*2+2));
    fY_s=fast_fading_overlay(t,sp,fcNR ,struct('K_dB',-Inf,'seed',uid*2+1));
    fY_l=fast_fading_overlay(t,sp,fcLTE,struct('K_dB',-Inf,'seed',uid*2+2));
    for i=1:nL
      sJam=atkNR(cfg,ue,cellLoad,servJamSet(i),true(N,1),sc);
      for j=1:nCh
        switch chans{j}
          case 'none',     sS=sJam;      lS=lJam;
          case 'rician',   sS=sJam+fR_s; lS=lJam+fR_l;
          case 'rayleigh', sS=sJam+fY_s; lS=lJam+fY_l;
        end
        acc{i,j}(u)=rlf(t,sS,lS,P,Qout,T310,aL3,gapP,gapDly,Th1,Th2,Hys,ttt);
      end
    end
  end
  for i=1:nL, for j=1:nCh, D{i,j}{d}=fin(acc{i,j}); end, end
  fprintf('  dep %d (%4.1f m/s) done\n',d,sp);
end
fprintf('\n Both-link RLF (D) [%%] vs serving-jam power (cluster mean [CI]): no-fading | Rician K=%g | Rayleigh\n',Kric);
fprintf('   servJam(dBm):'); fprintf('  %5d',servJamSet); fprintf('\n');
Dm=nan(nCh,nL); Dl=nan(nCh,nL); Dh=nan(nCh,nL);
for j=1:nCh
  nm=chans{j}; fprintf('   %-9s :',nm);
  for i=1:nL, [Dm(j,i),Dl(j,i),Dh(j,i)]=hb(D{i,j},nBoot); fprintf('  %4.0f',100*Dm(j,i)); end
  fprintf('\n');
end
% within-CI test: faded mean inside no-fading CI at every power
okR=true; okRay=true;
for i=1:nL
  if ~(Dm(2,i)>=Dl(1,i) && Dm(2,i)<=Dh(1,i)), okR=false; end
  if ~(Dm(3,i)>=Dl(1,i) && Dm(3,i)<=Dh(1,i)), okRay=false; end
end
maxShiftR=100*max(abs(Dm(2,:)-Dm(1,:))); maxShiftRay=100*max(abs(Dm(3,:)-Dm(1,:)));
fprintf('\n Max RLF shift from fading across the transition: Rician %.1f pp | Rayleigh %.1f pp\n',maxShiftR,maxShiftRay);
fprintf(' Faded transition within no-fading CI at every power: Rician %s | Rayleigh %s\n',tf(okR),tf(okRay));
if okR, fprintf(' -> small-scale fading changes variance, not the escape-denial RLF transition (robustness figure).\n');
else,   fprintf(' -> fading shifts RLF beyond CI at some power; report the faded curve, do not claim invariance.\n'); end
R=struct('servJamSet',servJamSet(:),'chan',{chans},'RLF_mean',Dm,'RLF_lo',Dl,'RLF_hi',Dh, ...
         'maxShift_rician_pp',maxShiftR,'maxShift_rayleigh_pp',maxShiftRay,'withinCI_rician',okR,'withinCI_rayleigh',okRay);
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
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); Dn=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if Dn<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(Dn,Dn,1); vals=[]; for dd=rs.', g=grp{dd}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function s=tf(b), if b, s='YES'; else, s='NO'; end, end
