function R = run_exp112_ttt_sweep(opts)
% RUN_EXP112_TTT_SWEEP  Comparative study across the full 3GPP timeToTrigger enum (TS 38.331):
% how TTT affects the premature-HO attack (M1) and the RSRP-trigger immunity, under full fidelity.
% ------------------------------------------------------------------------
% TTT enum (ms): 0 40 64 80 100 128 160 256 320 480 512 640 1024 1280 2560 5120.
% For each TTT: the SINR-B2 baseline premature rate (the attack must sustain the jam over TTT to
% fire; a tracker sustains it, so premature stays high but the *clean* trigger also shifts) vs the
% biased RSRP-B2 (F0) premature rate (judged against its OWN no-attack time; should stay ~0 at every
% TTT -- the sign-definite §7 bias cannot advance the trigger, so RTI immunity is TTT-independent).
% The SINR is built once per UE and all TTT values are scored on it (cheap).
%
%   R = run_exp112_ttt_sweep(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261129),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',30); standoff=getdef(opts,'standoff_m',20); jamH=getdef(opts,'jamHeight_m',1.5);
ttt_ms=getdef(opts,'ttt_ms',[0 40 64 80 100 128 160 256 320 480 512 640 1024 1280 2560 5120]);
margin=getdef(opts,'premMargin_s',0.2);
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1120000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2);
t=cfg.simTime.timeVector(:); N=numel(t); dt=cfg.simTime.dt_s;
nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz;
Gnr=10*log10(127); bwNR=7.2e6; dfNR=30e3;
pvN=eirp-umi_los_pathloss(max(standoff,10),fcNR,jamH,ueH,hE);
nK=numel(ttt_ms); PB=cell(nK,1); PD=cell(nK,1); HR=cell(nK,1);
for k=1:nK, PB{k}=cell(nDep,1); PD{k}=cell(nDep,1); HR{k}=cell(nDep,1); end

fprintf('EXP-112 TTT sweep | %d dep x %d UEs | tracker P_v %.1f dBm | TTT enum (ms): %s\n',nDep,nUE,pvN,num2str(ttt_ms));
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  pb=nan(nUE,nK); pd=nan(nUE,nK); hr=nan(nUE,nK);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc);
    servMove=atkNR(cfg,ue,cellLoad,pvN,true(N,1),sc);
    nrRSRP_b=apply_rsrp_bias(nrRSRP,pvN,bwNR,dfNR,Gnr,true(N,1));           % biased (attack affects RSRP too, +only)
    % precompute L3 chains (TTT-independent)
    fsClean=l3_filter(servClean,aL3); fsJam=l3_filter(servMove,aL3); fsRb=l3_filter(nrRSRP_b,aL3); fsR0=l3_filter(nrRSRP,aL3);
    [mgC,avC,~,smC]=inter_rat_meas_gap(lteClean,t,gapP,0,gapDly); gnC=l3_gapfilt(mgC,smC,aL3gap);
    for k=1:nK, ttt=ttt_ms(k)/1000; need=max(1,round(ttt/dt)); if ttt==0, need=1; end
      tClean =b2fire(fsClean,gnC,Th1,Th2,Hys,avC,need,t);                  % SINR-B2 clean at this TTT
      tSINRj =b2fire(fsJam,  gnC,Th1,Th2,Hys,avC,need,t);                  % SINR-B2 under serving jam
      pb(u,k)=prem(tSINRj,tClean,margin,servMove,t);                       % M1 premature (baseline)
      if isfinite(tClean), ix=find(t>=tClean,1); Th1r=fsR0(ix)+Hys+1e-6;
        tB2    =b2fire(fsRb,gnC,Th1r,Th2,Hys,avC,need,t);                  % biased RSRP-B2 (serving-leg immunity test)
        tB2_na =b2fire(fsR0,gnC,Th1r,Th2,Hys,avC,need,t);                  % RSRP-B2 no bias (own reference)
        pd(u,k)=prem(tB2,tB2_na,margin,servClean,t);                      % defended premature (vs own clean)
      else, pd(u,k)=0; end
      hr(u,k)=double(isfinite(tClean));                                   % legitimate HO still fires? (responsiveness)
    end
  end
  for k=1:nK, PB{k}{d}=pb(:,k); PD{k}{d}=pd(:,k); HR{k}{d}=hr(:,k); end
  fprintf('  dep %2d (%4.1f m/s) done\n',d,sp);
end

fprintf('\n PREMATURE-HO vs TTT (cluster 95%% CI; tracker P_v %.1f dBm)\n',pvN);
fprintf('   %-9s | %-20s | %-20s | %s\n','TTT (ms)','SINR-B2 premature %','RSRP-B2 premature %','clean HO fires %');
for k=1:nK, [mb,lb,hb_]=hb(PB{k},nBoot); [md,ld,hd]=hb(PD{k},nBoot); [mh,~,~]=hb(HR{k},nBoot);
  fprintf('   %7d  | %5.1f [%.1f,%.1f]      | %5.1f [%.1f,%.1f]      | %5.1f\n',ttt_ms(k),100*mb,100*lb,100*hb_,100*md,100*ld,100*hd,100*mh);
end

rows={}; for k=1:nK, [mb,~,~]=hb(PB{k},nBoot); [md,~,~]=hb(PD{k},nBoot); [mh,~,~]=hb(HR{k},nBoot); rows(end+1,:)={ttt_ms(k),100*mb,100*md,100*mh}; end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'ttt_ms','sinr_prem_pct','rsrp_prem_pct','clean_ho_pct'}),fullfile(out,'EXP112_ttt_sweep.csv'));
R=struct('rows',{rows},'nDep',nDep);
fprintf(['\n Read: across the whole 3GPP TTT enum, the SINR-B2 baseline stays premature-attackable while the\n'...
    ' biased RSRP-B2 stays ~0%% -- RTI immunity is TTT-independent (sign-definite bias). Larger TTT also delays\n'...
    ' the legitimate HO (clean-HO column), the standard responsiveness cost. Saved EXP112.\n']);
end

% ===== helpers ===========================================================
function tt=b2fire(fs,gn,Th1,Th2,Hys,av,need,t)
fs=fs(:); gn=gn(:); av=logical(av(:)); entry=(fs+Hys<Th1)&(gn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function p=prem(tTrig,tRef,margin,serv,t)
if isfinite(tTrig)&&isfinite(tRef)&&tTrig<tRef-margin, ix=find(t>=tTrig,1); p=double(serv(ix)>0); else, p=0; end
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for dd=rs.', g=grp{dd}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
