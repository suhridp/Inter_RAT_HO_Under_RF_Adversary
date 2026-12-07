function R = run_exp105_pingpong_taxonomy(opts)
% RUN_EXP105_PINGPONG_TAXONOMY  Ping-pong with the full intra/inter x ABA/ABC taxonomy (v5).
% ------------------------------------------------------------------------
% Exercises mobility_cycle_count_v5 over three arms on edge-roam UEs that sit at an NR-NR
% boundary (so intra-NR A3 oscillation is physically possible) with an LTE overlay (so
% inter-RAT oscillation is possible):
%   clean     : no attack -> baseline oscillation from geometry alone (should be low)
%   attacked  : two-band alternating jam. The NR jam ALTERNATES between the serving cell and
%               its best NR neighbour (serving jammed -> neighbour looks best -> A3 away ->
%               jam flips -> A3 back = intra-NR ping-pong); the LTE leg is jammed on the
%               complementary phase (NR<->LTE bounce = inter-RAT ping-pong).
%   defended  : B1 absolute return + longer min-time-of-stay + larger A3 hysteresis (resists
%               both intra and inter oscillation).
% Reports the four bins (intraABA, intraABC, interABA, interABC) per UE, cluster-bootstrap CI.
%
%   R = run_exp105_pingpong_taxonomy(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261127),'twister');
cfg=config_expo1(); cfg.w2.sectorsPerCell=getdef(opts,'sectorsPerCell',1);
cfg.measurement.l3Filter.enabled=false;
epre=getdef(opts,'epreFrac',0.10); cfg.nr.referenceSignal.rsAllocationFraction=epre; cfg.lte.referenceSignal.rsAllocationFraction=epre;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[5 7.5 10 12.5 15 17.5 20]);
jam=getdef(opts,'jam_dBm',-50); pd=getdef(opts,'phase_s',1.6); cyc=2*pd;
nBoot=getdef(opts,'nBoot',2000); idBase=getdef(opts,'idBase',1050000);
t=cfg.simTime.timeVector(:); N=numel(t); nC=cfg.w2.numNRcells; cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);

Mbase=mobility_frozen_config(cfg,struct('triggerQuantity','SINR')); Mbase.t=t;
armN={'clean','attacked','defended'}; bins={'intraABA','intraABC','interABA','interABC'};
ACC=cell(3,4); for a=1:3, for b=1:4, ACC{a,b}=cell(nDep,1); end, end
PPt=cell(3,1); for a=1:3, PPt{a}=cell(nDep,1); end   % total ping-pong per UE

fprintf('EXP-105 ping-pong taxonomy (v5) | %d dep x %d UEs | jam %g dBm | intra+inter x ABA/ABC\n',nDep,nUE,jam);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  b1=nan(nUE,4); b2=nan(nUE,4); b3=nan(nUE,4); pt=nan(nUE,3);
  for u=1:nUE, uid=off+u; ph=rand*cyc;
    mk1=(mod(t-ph,cyc)<pd); mk2=~mk1;                                  % complementary alternating phases
    ue=w2_build_multicell_env(cfg,w2_edge_roam_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf);
    [~,ord]=sort(nrC(1,:),'descend'); sc=ord(1); nb=ord(min(2,numel(ord)));  % serving + best NR neighbour
    % ---- clean ----
    nrClean=nrC; lteClean=lteC;
    % ---- attacked: NR jam alternates sc<->nb; LTE jammed on phase 2 ----
    nrJ=nrC; nrJ(:,sc)=atkNR(cfg,ue,cellLoad,jam,mk1,sc); nrJ(:,nb)=atkNR(cfg,ue,cellLoad,jam,mk2,nb);
    lteJ=atkLTE(cfg,ue,cellLoad,jam,mk2,N);
    % ---- arms via v5 ----
    Mc=Mbase; Mc.servCellId=sc; Mc.returnEvent='B2'; Mc.MTS=1.0;
    Ma=Mc;
    Md=Mbase; Md.servCellId=sc; Md.returnEvent='B1'; Md.MTS=3.0; Md.a3Offset_dB=6.0; Md.returnMargin=max(getf(Md,'returnMargin',0),2.0);
    rC=mobility_cycle_count_v5(nrClean,lteClean,nrClean,lteClean,Mc);
    rA=mobility_cycle_count_v5(nrJ,    lteJ,     nrJ,    lteJ,    Ma);
    rD=mobility_cycle_count_v5(nrJ,    lteJ,     nrJ,    lteJ,    Md);
    b1(u,:)=[rC.intraABA rC.intraABC rC.interABA rC.interABC]; pt(u,1)=rC.pingpong;
    b2(u,:)=[rA.intraABA rA.intraABC rA.interABA rA.interABC]; pt(u,2)=rA.pingpong;
    b3(u,:)=[rD.intraABA rD.intraABC rD.interABA rD.interABC]; pt(u,3)=rD.pingpong;
  end
  for b=1:4, ACC{1,b}{d}=b1(:,b); ACC{2,b}{d}=b2(:,b); ACC{3,b}{d}=b3(:,b); end
  PPt{1}{d}=pt(:,1); PPt{2}{d}=pt(:,2); PPt{3}{d}=pt(:,3);
  fprintf('  dep %2d (%4.1f m/s) done\n',d,sp);
end

fprintf('\n PING-PONG TAXONOMY (mean cycles/UE, cluster 95%% CI)\n');
fprintf('   %-9s | %-16s %-16s %-16s %-16s | %-14s\n','arm',bins{:},'TOTAL');
for a=1:3
  s=sprintf('   %-9s |',armN{a});
  for b=1:4, [m,lo,hi]=hb(ACC{a,b},nBoot); s=[s sprintf(' %5.2f[%.2f,%.2f] ',m,lo,hi)]; end %#ok<AGROW>
  [mt,lt,ht]=hb(PPt{a},nBoot); s=[s sprintf('| %5.2f[%.2f,%.2f]',mt,lt,ht)]; %#ok<AGROW>
  fprintf('%s\n',s);
end

rows={}; for a=1:3, for b=1:4, [m,lo,hi]=hb(ACC{a,b},nBoot); rows(end+1,:)={armN{a},bins{b},m,lo,hi}; end, end %#ok<AGROW>
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'arm','bin','cyc_per_ue','lo','hi'}),fullfile(out,'EXP105_pingpong_taxonomy.csv'));
R=struct('rows',{rows},'nDep',nDep,'nUE',nUE);
fprintf(['\n Read: clean ~ low in all four bins; attacked populates intra (NR-cell alternation) and inter\n'...
    ' (NR<->LTE bounce) ping-pong; defended (B1 + longer MTS + larger A3 hysteresis) suppresses both. The\n'...
    ' four-bin split is the taxonomy the paper reports. Saved EXP105.\n']);
end

% ===== helpers ===========================================================
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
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
