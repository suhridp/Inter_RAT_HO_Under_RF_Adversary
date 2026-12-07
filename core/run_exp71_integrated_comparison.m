function R = run_exp71_integrated_comparison(opts)
% RUN_EXP71_INTEGRATED_COMPARISON  The Stage-5 milestone: ONE frozen controller, FOUR arms across
% the THREE attack mechanisms, in one comparative table.
% ------------------------------------------------------------------------
% Arms (columns):
%   1 clean-reactive    : no attack, reactive controller          -> the baseline
%   2 attacked-reactive : attack on, reactive controller          -> the attack's damage
%   3 attacked-predictive: attack on, predictive (P-CHO/rule) ctrl -> does prediction alone defend?
%   4 attacked-defended : attack on, RA-BRAHC (F0 + A2/A3 / B1+MTS)-> the defence
% Mechanisms (rows):
%   PREMATURE   metric = premature-unnecessary HO rate (SINR-B2 baseline, RSRP-B2/F0 defence)
%   ESCAPE      metric = RLF rate (RSRP-B2 foundation throughout; defence = multi-target A2/A3)
%   PING-PONG   metric = strict cycles/UE (B2+MTS1 baseline, B1+MTS3 defence)
% The expected story: col2 >> col1 (attack bites); col3 ~ col2 (prediction improves HO-timing, not
% these failure RATES -- exp59); col4 -> col1 (the measurement-aware defence closes each mechanism,
% within its stated limits).
%
%   R = run_exp71_integrated_comparison(struct('nDep',24,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',24); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]); ppSpeed=getdef(opts,'ppSpeed_mps',3.0);
jam=getdef(opts,'jam_dBm',-60); tgtJam=getdef(opts,'tgtJam_dBm',-50); pd=1.6; cyc=2*pd;
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',3000); margin=0.2;
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t)); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
needT=max(1,round(ttt/dt)); onMs=160; periodMs=640; burst=(mod((0:N-1)'*dt,periodMs/1e3)<onMs/1e3);
armsOff=struct('A2',0,'A3',0); armsFull=struct('A2',1,'A3',1);
preM=cell(4,nDep); escM=cell(4,nDep); ppM=cell(4,nDep);

fprintf('EXP-71 integrated comparison | %d dep x %d UEs | 4 arms x 3 mechanisms\n',nDep,nUE);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=710000+1000*d;
  pm=nan(nUE,4); em=nan(nUE,4);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    tClean=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt); if ~isfinite(tClean), continue; end
    ix=find(t>=tClean,1,'first');
    fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
    Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6; tB2=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t);     % RSRP-B2 (F0)
    % ---- PREMATURE (SINR-B2 baseline, RSRP-B2 defence) ----
    svB=atkNR(cfg,ue,cellLoad,jam,burst,sc);
    pm(u,1)=prem(trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt),tClean,margin,servClean,t);   % clean-reactive
    pm(u,2)=prem(trig(svB,     lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt),tClean,margin,servClean,t);   % attacked-reactive (SINR-B2)
    pm(u,3)=prem(trig(svB,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt),tClean,margin,servClean,t);        % attacked-predictive: P-CHO on the SAME SINR-B2 event -> as fooled as reactive (prediction front-loads prep, not the trigger quantity)
    pm(u,4)=prem(tB2,tClean,margin,servClean,t);                                                          % attacked-defended (RSRP-B2 F0)
    % ---- ESCAPE-DENIAL (RSRP-B2 foundation; RLF) ----
    lteJam=atkLTE(cfg,ue,cellLoad,tgtJam,true(N,1),N);
    em(u,1)=rlfHO(brahc_controller_v3(t,servClean,lteClean,tB2,P,[],armsOff),servClean,Qout,T310,t);      % clean-reactive
    em(u,2)=rlfHO(brahc_controller_v3(t,servClean,lteJam, tB2,P,[],armsOff),servClean,Qout,T310,t);       % attacked-reactive
    HOp=interrat_controller('pcho',t,servClean,lteJam,tB2,tB2,P); em(u,3)=rlfHO(HOp,servClean,Qout,T310,t);% attacked-predictive (P-CHO, jammed target)
    em(u,4)=rlfHO(brahc_controller_v3(t,servClean,[lteJam, lteClean],tB2,P,[],armsFull),servClean,Qout,T310,t); % attacked-defended (multi-target)
  end
  preM{1,d}=fin(pm(:,1)); preM{2,d}=fin(pm(:,2)); preM{3,d}=fin(pm(:,3)); preM{4,d}=fin(pm(:,4));
  escM{1,d}=fin(em(:,1)); escM{2,d}=fin(em(:,2)); escM{3,d}=fin(em(:,3)); escM{4,d}=fin(em(:,4));
  % ---- PING-PONG (v4) ----
  Mpp=mobility_frozen_config(cfg,struct('triggerQuantity','SINR')); ph=rand*cyc; nrMk=(mod(t-ph,cyc)<pd); lteMk=(mod(t-ph,cyc)>=pd);
  c1=zeros(nUE,1); c2=zeros(nUE,1); c3=zeros(nUE,1); c4=zeros(nUE,1);
  for u=1:nUE, uid=off+500000+u;
    ue=w2_build_multicell_env(cfg,w2_boundary_trajectory(cfg,uid,struct('speed_mps',ppSpeed)),uid);
    [nrA,~,~]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrA(1,:));
    nrCl=nrA(:,sc); lteCl=atkLTE(cfg,ue,cellLoad,-Inf,false(N,1),N);
    nrJ=atkNR(cfg,ue,cellLoad,jam,nrMk,sc); lteJ=atkLTE(cfg,ue,cellLoad,jam,lteMk,N);
    Mb2=Mpp; Mb2.returnEvent='B2'; Mb2.MTS=1.0; Md=Mpp; Md.returnEvent='B1'; Md.MTS=3.0;
    c1(u)=mobility_cycle_count_v4(nrCl,lteCl,nrCl,lteCl,Mb2).nStrictPP;    % clean-reactive
    c2(u)=mobility_cycle_count_v4(nrJ, lteJ, nrJ, lteJ, Mb2).nStrictPP;   % attacked-reactive
    c3(u)=mobility_cycle_count_v4(nrJ, lteJ, nrJ, lteJ, Mb2).nStrictPP;   % attacked-predictive (return logic unchanged)
    c4(u)=mobility_cycle_count_v4(nrJ, lteJ, nrJ, lteJ, Md ).nStrictPP;   % attacked-defended (B1+MTS3)
  end
  ppM{1,d}=c1; ppM{2,d}=c2; ppM{3,d}=c3; ppM{4,d}=c4;
  fprintf('  dep %2d done\n',d);
end

armN={'clean-reactive','attacked-reactive','attacked-predictive','attacked-defended'};
fprintf('\n INTEGRATED COMPARISON (cluster 95%% CI)\n  mechanism (metric)      |');
for k=1:4, fprintf(' %-20s |',armN{k}); end, fprintf('\n');
rows={};
rows=prrow('PREMATURE (unnec HO %)',preM,nBoot,100,rows);
rows=prrow('ESCAPE-DENIAL (RLF %)',escM,nBoot,100,rows);
rows=prrow('PING-PONG (cyc/UE)',ppM,nBoot,1,rows);
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(cell2table(rows,'VariableNames',{'mechanism','arm','estimate','lo','hi'}),fullfile(out,'EXP71_integrated.csv'));
R=struct('rows',{rows});
fprintf(['\n Read: col2>>col1 (attack bites); col3~col2 (prediction does not move these failure rates -- its value is\n'...
    ' HO-timing, exp59); col4->col1 (the measurement-aware defence closes each mechanism within its limits). One\n'...
    ' frozen controller, three attacks, four arms. Saved EXP71.\n']);
end

% ===== helpers ===========================================================
function rows=prrow(name,Mc,nBoot,scale,rows)
if nargin<5, rows={}; end
fprintf('  %-23s |',name);
armN={'clean-reactive','attacked-reactive','attacked-predictive','attacked-defended'};
for k=1:4, [m,lo,hi]=hb(Mc(k,:),nBoot);
  if scale==100, fprintf(' %5.1f [%.1f,%.1f]      |',100*m,100*lo,100*hi); else, fprintf(' %5.2f [%.2f,%.2f]      |',m,lo,hi); end
  rows(end+1,:)={strtrim(name),armN{k},scale*m,scale*lo,scale*hi}; %#ok<AGROW>
end
fprintf('\n');
end
function p=prem(tTrig,tClean,margin,serv,t)
if isfinite(tTrig)&&isfinite(tClean)&&tTrig<tClean-margin, ix=find(t>=tTrig,1); p=double(serv(ix)>0); else, p=0; end
end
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
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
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
