function R = run_exp54_energy_matched(opts)
% RUN_EXP54_ENERGY_MATCHED  Is the SECOND (NR) band necessary, or is the alternating-band
% advantage just higher total energy/duty? (reviewer 1.3, the decisive two-band test).
% ------------------------------------------------------------------------
% The exp50 ALT attacker jams one band 100% of the time (NR half-cycle + LTE half-cycle),
% while LTE-only at 50% duty jams half the time -> ALT uses ~2x the energy. This experiment
% removes that confound: it sweeps a SINGLE-band LTE jammer across ON-fractions {25,50,75,100}%
% of the same 3.2 s cycle and compares against ALT at matched energy. All use the same peak
% power, the same completed-handover procedure (mobility_cycle_count_v3), one global phase per
% deployment, and the boundary overlap trajectory.
%
% The key comparison is at EQUAL total energy: ALT (100% duty) vs LTE-only-100% (100% duty).
% If no single-band LTE schedule reaches ALT's cycles -- in particular if LTE-only COLLAPSES at
% high duty (continuous LTE jam blocks the forward NR->LTE handover, so the UE cannot leave NR
% to ping-pong) -- then the second band is NECESSARY, not merely higher energy. If some LTE-only
% duty matches ALT at equal/less energy, the two-band claim must be narrowed to "more effective
% than the tested 50%-duty LTE-only", not "necessary".
%
%   R = run_exp54_energy_matched(struct('nDep',12,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',12); nUE=getdef(opts,'nUEPerDep',20);
speed=getdef(opts,'speed_mps',3.0); jam=getdef(opts,'jam_dBm',-60); pd=getdef(opts,'phaseDur_s',1.6);
ltefracs=getdef(opts,'lteDuty',[0.25 0.50 0.75 1.00]);
aL3=getdef(opts,'l3Coeff',0.1294); aL3gap=getdef(opts,'l3CoeffGap',0.242);
gapP=getdef(opts,'gapPeriod_s',0.080); gapDly=getdef(opts,'measDelay_s',0.006);
nBoot=getdef(opts,'nBoot',3000); idBase=getdef(opts,'idBase',400000);
P=interrat_architecture_config(cfg,'A1'); cyc=2*pd;
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
p=struct('t',t,'aL3',aL3,'aL3gap',aL3gap,'gapP',gapP,'gapDly',gapDly, ...
    'Th1',cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12),'Th2',cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8), ...
    'Hys',cg(cfg,{'mobility','hysteresis_dB'},2),'ttt',cg(cfg,{'mobility','ttt_s'},0.320), ...
    'MTS',getdef(opts,'minTOS_s',1.0),'accessSINR',P.accessSINR_dB,'accessDwell',0.040, ...
    'cmdLead',P.T_decision_s+P.T_prep_s+P.T_cmd_s,'T304',P.T304_s,'T_PP',5.0,'nrCellId',1);
nL=numel(ltefracs); nCfg=nL+1;   % LTE-only duties + ALT
alt=cell(nDep,1); lteD=cell(nL,nDep);

fprintf('EXP-54 energy-matched: single-band LTE duty sweep vs ALT | %d dep x %d UEs | boundary @ %g m/s | jam %g\n', ...
    nDep,nUE,speed,jam);
for d=1:nDep, off=idBase+1000*d;
  ph=rand*cyc;                                   % one global phase per deployment
  nrMaskA=(mod(t-ph,cyc)<pd);                    % ALT: NR jammed first half
  lteMaskA=(mod(t-ph,cyc)>=pd);                  % ALT: LTE jammed second half
  a=zeros(nUE,1); ld=zeros(nUE,nL);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_boundary_trajectory(cfg,uid,struct('speed_mps',speed)),uid);
    [nrA,~,lteA]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrA(1,:));
    nrClean=nrA(:,sc); lteClean=lteA;
    nrJA=atkNR(cfg,ue,cellLoad,jam,nrMaskA,sc); lteJA=atkLTE(cfg,ue,cellLoad,jam,lteMaskA,N);
    a(u)=mobility_cycle_count_v3(nrJA,lteJA,p).nStrictPP;         % ALT reference
    for k=1:nL
      lm=(mod(t-ph,cyc) < ltefracs(k)*cyc);                      % LTE-only, duty = ltefracs(k)
      lteJ=atkLTE(cfg,ue,cellLoad,jam,lm,N);
      ld(u,k)=mobility_cycle_count_v3(nrClean,lteJ,p).nStrictPP;  % NR clean, single-band LTE
    end
  end
  alt{d}=a; for k=1:nL, lteD{k,d}=ld(:,k); end
  fprintf('  dep %d done\n', d);
end

fprintf('\n COMPLETED STRICT PING-PONG cycles/UE vs total jammer energy (duty), cluster 95%% CI\n');
fprintf(' config            | duty(energy) | cycles/UE [CI]        | cycles per unit energy\n');
rows={};
[ma,la,ha]=hb(alt,nBoot);
for k=1:nL
  [m,lo,hi]=hb(lteD(k,:),nBoot); e=ltefracs(k);
  fprintf('  LTE-only %3.0f%%     |   %4.2f       | %5.2f [%.2f, %.2f]   | %5.2f\n', 100*e, e, m,lo,hi, m/max(e,eps));
  rows(end+1,:)={sprintf('LTE_%02.0f',100*e),e,m,lo,hi,m/max(e,eps)}; %#ok<AGROW>
end
fprintf('  ALT (NR+LTE)      |   1.00       | %5.2f [%.2f, %.2f]   | %5.2f\n', ma,la,ha, ma/1.0);
rows(end+1,:)={'ALT',1.00,ma,la,ha,ma}; %#ok<AGROW>
T=cell2table(rows,'VariableNames',{'config','duty_energy','cycles_mean','lo','hi','cycles_per_energy'});
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(T,fullfile(out,'EXP54_energy_matched.csv'));
R=struct('T',T);
fprintf(['\n Read (reviewer 1.3): compare ALT (duty 1.0) with LTE-only-100%% (duty 1.0) at EQUAL ENERGY. If ALT >>\n'...
    ' LTE-only-100%%, the second band is NECESSARY, not just more energy. Expect LTE-only to peak at moderate duty\n'...
    ' and COLLAPSE toward 0 at 100%% (continuous LTE jam blocks the forward NR->LTE handover, so the UE cannot\n'...
    ' leave NR to ping-pong). If instead some LTE-only duty MATCHES ALT at equal/less energy, narrow the two-band\n'...
    ' claim to "more effective than tested LTE-only", not "necessary". The numbers decide. Saved EXP54.\n']);
end

% ===== helpers ===========================================================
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
