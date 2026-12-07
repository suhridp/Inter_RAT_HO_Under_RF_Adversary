function R = run_exp51_pingpong_defence(opts)
% RUN_EXP51_PINGPONG_DEFENCE  Which configuration defends against the validated alternating-
% band ping-pong attack? Tests the candidate levers EMPIRICALLY (not by assumption).
% ------------------------------------------------------------------------
% The exp50 attack (blind alternating-band, 1.6 s phase) is held fixed; only the network's
% mobility configuration changes. Candidate defences:
%   (a) minimum-time-of-stay (MTS) sweep {1,2,3,4} s   -- rate-limit switching;
%   (b) return hysteresis Hys {2,4,6} dB               -- widen the dead-band;
%   (c) return EVENT type: B2 (serving-sensitive, mobility_cycle_count_v3) vs B1 (absolute
%       NR-recovery, mobility_cycle_count_v2) -- does an absolute-recovery return help when
%       the attacker UNJAMS NR each cycle?  (Tested, not assumed.)
% Metric: completed strict ping-pong cycles/UE under attack, cluster 95% CI. A config that
% drives this toward 0 is a working defence.
%
%   R = run_exp51_pingpong_defence(struct('nDep',8,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',8); nUE=getdef(opts,'nUEPerDep',20);
speed=getdef(opts,'speed_mps',3.0); jam=getdef(opts,'jam_dBm',-60); pd=getdef(opts,'phaseDur_s',1.6);
aL3=getdef(opts,'l3Coeff',0.1294); aL3gap=getdef(opts,'l3CoeffGap',0.242);
gapP=getdef(opts,'gapPeriod_s',0.080); gapDly=getdef(opts,'measDelay_s',0.006);
nBoot=getdef(opts,'nBoot',3000); idBase=getdef(opts,'idBase',370000);
P=interrat_architecture_config(cfg,'A1');
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
ttt=cg(cfg,{'mobility','ttt_s'},0.320);
base=struct('t',t,'aL3',aL3,'aL3gap',aL3gap,'gapP',gapP,'gapDly',gapDly,'Th1',Th1,'Th2',Th2,'Hys',2, ...
    'ttt',ttt,'MTS',1.0,'accessSINR',P.accessSINR_dB,'accessDwell',0.040, ...
    'cmdLead',P.T_decision_s+P.T_prep_s+P.T_cmd_s,'T304',P.T304_s,'T_PP',5.0,'nrCellId',1,'returnMargin',3.0);
% defence configs: {label, engine, field-overrides}
defs={ 'B2 return, MTS 1s (baseline)','v3',struct('MTS',1.0); ...
       'B2 return, MTS 2s','v3',struct('MTS',2.0); ...
       'B2 return, MTS 3s','v3',struct('MTS',3.0); ...
       'B2 return, MTS 4s','v3',struct('MTS',4.0); ...
       'B2 return, Hys 4dB','v3',struct('Hys',4); ...
       'B2 return, Hys 6dB','v3',struct('Hys',6); ...
       'B1 return (absolute), MTS 1s','v2',struct('MTS',1.0); ...
       'B1 return (absolute), MTS 3s','v2',struct('MTS',3.0) };
nDef=size(defs,1); acc=cell(nDef,nDep);

fprintf('EXP-51 ping-pong defence | alternating attack (phase %.1fs, jam %g) fixed | %d dep x %d UEs\n', pd,jam,nDep,nUE);
for d=1:nDep, off=idBase+1000*d;
  ph=rand*2*pd;                                    % one global phase per deployment
  nrMask=(mod(t-ph,2*pd)<pd); lteMask=(mod(t-ph,2*pd)>=pd);
  val=zeros(nUE,nDef);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_boundary_trajectory(cfg,uid,struct('speed_mps',speed)),uid);
    [nrA,~,lteA]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrA(1,:));
    nrJ=atkNR(cfg,ue,cellLoad,jam,nrMask,sc); lteJ=atkLTE(cfg,ue,cellLoad,jam,lteMask,N);
    for k=1:nDef
      p=applyov(base,defs{k,3});
      if strcmp(defs{k,2},'v3')
        val(u,k)=mobility_cycle_count_v3(nrJ,lteJ,p).nStrictPP;
      else
        val(u,k)=mobility_cycle_count_v2(nrJ,nrJ,lteJ,p).nStrictPP;   % B1 absolute return
      end
    end
  end
  for k=1:nDef, acc{k,d}=val(:,k); end
  fprintf('  dep %d done\n', d);
end

fprintf('\n COMPLETED STRICT PING-PONG cycles/UE under the FIXED alternating attack (cluster 95%% CI)\n');
rows={};
for k=1:nDef
  [m,lo,hi]=hb(acc(k,:),nBoot);
  fprintf('  %-32s : %5.2f [%.2f, %.2f]  %s\n', defs{k,1}, m,lo,hi, tern(hi<2,'DEFENDS','vulnerable'));
  rows(end+1,:)={defs{k,1},m,lo,hi}; %#ok<AGROW>
end
T=cell2table(rows,'VariableNames',{'config','cycles_mean','lo','hi'});
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(T,fullfile(out,'EXP51_pingpong_defence.csv'));
R=struct('T',T);
fprintf(['\n Read: the attack is held fixed; only the network config changes. The lever that drives cycles/UE toward\n'...
    ' 0 is the real defence. If MTS >= the jammer cycle suppresses it, MTS-hardening is the mitigation. If B1 return\n'...
    ' still ping-pongs (the attacker unjams NR each cycle), an absolute-recovery return does NOT defend -- report that\n'...
    ' honestly. Whichever works is the standards-compatible ping-pong mitigation RA-BRAHC should adopt. Saved EXP51.\n']);
end

% ===== helpers ===========================================================
function p=applyov(base,ov), p=base; f=fieldnames(ov); for i=1:numel(f), p.(f{i})=ov.(f{i}); end, end
function s=tern(c,a,b), if c, s=a; else, s=b; end, end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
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
