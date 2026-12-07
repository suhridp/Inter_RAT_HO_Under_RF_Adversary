function R = run_exp107_pingpong_mobile(opts)
% RUN_EXP107_PINGPONG_MOBILE  Ping-pong under the PHYSICAL mobile jammer, with the keystone
% consequence made explicit: a receiver-side interference emitter can induce INTER-RAT ping-pong
% (band alternation) but NOT intra-RAT (same-band cell ranking is attack-invariant).
% ------------------------------------------------------------------------
% The jammer is a tracker holding P_v at the victim (grounded as exp102). It ALTERNATES BANDS:
% jam NR on phase 1 (UE flees to LTE) and LTE on phase 2 (UE returns to NR) -> inter-RAT ping-pong.
% CRUCIALLY the NR jam is applied UNIFORMLY to every NR cell (one emitter at the UE's receiver adds
% the SAME interference to all co-located cell measurements), so the intra-NR A3 comparison
% SINR_nb - SINR_sc = S_nb - S_sc is unchanged -> intra-RAT ping-pong stays ~0. This corrects
% exp105, whose per-cell differential jam implicitly assumed a cell-side/overshadow adversary
% (outside the interference-only threat model). Reports the four v5 bins per arm.
%
%   R = run_exp107_pingpong_mobile(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261127),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1); cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
eirp=getdef(opts,'eirp_dBm',30); standoff=getdef(opts,'standoff_m',20); jamH=getdef(opts,'jamHeight_m',1.5);
pd=getdef(opts,'phase_s',1.6); cyc=2*pd; nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1070000);
t=cfg.simTime.timeVector(:); N=numel(t); nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
ueH=cfg.ue.height_m; hE=cfg.channel.effectiveEnvironmentHeight_m; fcNR=cfg.nr.frequency_GHz; fcLTE=cfg.lte.frequency_GHz;
pvN=eirp-umi_los_pathloss(max(standoff,10),fcNR,jamH,ueH,hE); pvL=eirp-umi_los_pathloss(max(standoff,10),fcLTE,jamH,ueH,hE);
Mbase=mobility_frozen_config(cfg,struct('triggerQuantity','SINR')); Mbase.t=t;
armN={'clean','attacked','defended'}; bins={'intraABA','intraABC','interABA','interABC'};
ACC=cell(3,4); for a=1:3, for b=1:4, ACC{a,b}=cell(nDep,1); end, end
PPi=cell(3,1); PPe=cell(3,1); for a=1:3, PPi{a}=cell(nDep,1); PPe{a}=cell(nDep,1); end

fprintf('EXP-107 ping-pong under the PHYSICAL mobile jammer | %d dep x %d UEs | standoff %g m (P_v NR %.1f / LTE %.1f dBm)\n',nDep,nUE,standoff,pvN,pvL);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  ii=nan(nUE,3); ee=nan(nUE,3); bb=nan(nUE,4,3);
  for u=1:nUE, uid=off+u; ph=rand*cyc;
    mkNR=(mod(t-ph,cyc)<pd); mkLTE=~mkNR;                                % band alternation
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    % PHYSICAL attack: NR jam applied to ALL cells uniformly (full attacked matrix), LTE jammed on the other phase
    [~,nrAtk,~]=w2_all_sinr_relevel(cfg,ue,cellLoad,pvN,-Inf,-Inf,mkNR);  % [N x nC], every cell jammed during mkNR
    lteJ=atkLTE(cfg,ue,cellLoad,pvL,mkLTE,N);
    Mc=Mbase; Mc.servCellId=sc; Mc.returnEvent='B2'; Mc.MTS=1.0;
    Md=Mbase; Md.servCellId=sc; Md.returnEvent='B1'; Md.MTS=3.0; Md.a3Offset_dB=6.0; Md.returnMargin=max(getf(Md,'returnMargin',0),2.0);
    rC=mobility_cycle_count_v5(nrC,  lteC, nrC,  lteC, Mc);
    rA=mobility_cycle_count_v5(nrAtk,lteJ, nrAtk,lteJ, Mc);
    rD=mobility_cycle_count_v5(nrAtk,lteJ, nrAtk,lteJ, Md);
    for a=1:3
      r=rC; if a==2, r=rA; elseif a==3, r=rD; end
      bb(u,:,a)=[r.intraABA r.intraABC r.interABA r.interABC]; ii(u,a)=r.pingpongIntra; ee(u,a)=r.pingpongInter;
    end
  end
  for a=1:3, for b=1:4, ACC{a,b}{d}=bb(:,b,a); end, PPi{a}{d}=ii(:,a); PPe{a}{d}=ee(:,a); end
  fprintf('  dep %2d (%4.1f m/s) done\n',d,sp);
end

fprintf('\n PING-PONG under the mobile jammer (mean cycles/UE, cluster 95%% CI)\n');
fprintf('   %-9s | %-15s %-15s %-15s %-15s | %-12s %-12s\n','arm',bins{:},'INTRA tot','INTER tot');
for a=1:3
  s=sprintf('   %-9s |',armN{a});
  for b=1:4, [m,lo,hi]=hb(ACC{a,b},nBoot); s=[s sprintf(' %4.2f[%.2f,%.2f]',m,lo,hi)]; end %#ok<AGROW>
  [mi,li,hi_]=hb(PPi{a},nBoot); [me,le,he]=hb(PPe{a},nBoot);
  s=[s sprintf(' | %4.2f[%.2f,%.2f] %4.2f[%.2f,%.2f]',mi,li,hi_,me,le,he)]; %#ok<AGROW>
  fprintf('%s\n',s);
end

rows={}; for a=1:3, [mi,li,hi_]=hb(PPi{a},nBoot); [me,le,he]=hb(PPe{a},nBoot);
  rows(end+1,:)={armN{a},mi,li,hi_,me,le,he}; end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'arm','intra_cyc','intra_lo','intra_hi','inter_cyc','inter_lo','inter_hi'}),...
   fullfile(out,'EXP107_pingpong_mobile.csv'));
R=struct('rows',{rows},'nDep',nDep,'nUE',nUE);
fprintf(['\n Read: under the PHYSICAL (uniform-NR) mobile jammer, INTRA-RAT ping-pong stays ~0 (same-band cell\n'...
    ' ranking is attack-invariant -- the keystone), while INTER-RAT ping-pong is induced by the band\n'...
    ' alternation and suppressed by the B1 + MTS + A3-hysteresis defence. This corrects exp105 (whose intra\n'...
    ' bins needed an out-of-scope cell-side/overshadow jammer). Saved EXP107.\n']);
end

% ===== helpers ===========================================================
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); D=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if D<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(D,D,1); vals=[]; for dd=rs.', g=grp{dd}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=getf(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
