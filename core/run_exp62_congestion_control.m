function R = run_exp62_congestion_control(opts)
% RUN_EXP62_CONGESTION_CONTROL  Benign-congestion gating test: because D0 flags congestion
% IDENTICALLY to jamming (healthy RSRP, collapsed SINR), does the module delay or BLOCK
% legitimate handovers when the target is merely congested, with NO attacker present?
% ------------------------------------------------------------------------
% Bounds the false-intervention cost. The UE is in genuine mobility (NR serving declining toward
% the LTE boundary) and must hand over; the single LTE target is CONGESTED (its SINR lowered,
% RSRP untouched) but NOT attacked. Congestion is modelled as a fixed SINR reduction on the clean
% LTE target [A] -- it drives the target through the band between accessSINR (0 dB, reactive can
% still RACH) and the module's viability threshold (3 dB, A2 deems it jammed-not-weak). If the
% module HOLDS/skips a target reactive would have used, the UE misses its window and the declining
% NR eventually RLFs: that RLF gap (full - reactive) IS the false-intervention cost.
%
% Reports, per congestion level, each controller's HO-success and RLF so the culprit arm is visible.
%   R = run_exp62_congestion_control(struct('nDep',16,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',16); nUE=getdef(opts,'nUEPerDep',25); speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
congDrops=getdef(opts,'congDrop_dB',[0 5 10 15 20 25]);         % congestion = SINR reduction on target (wide enough to cross the [0,3] dB viability band)
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',3000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
armSet={struct('A2',0,'A3',0),struct('A2',1,'A3',0),struct('A2',0,'A3',1),struct('A2',1,'A3',1)};
armName={'reactive','+A2','+A3','full'}; nCong=numel(congDrops);
RLF=cell(4,nCong,nDep); SUC=cell(4,nCong,nDep);

fprintf('EXP-62 benign-congestion control | %d dep x %d UEs | congestion SINR-drop sweep %s dB | NO attacker\n', ...
    nDep,nUE,mat2str(congDrops));
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=760000+1000*d;
  rr=nan(nUE,4,nCong); ss=nan(nUE,4,nCong);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    tSc=trig(servClean,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    if ~isfinite(tSc), continue; end
    ix=find(t>=tSc,1,'first');
    fsN=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
    Th1r=fsN(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6;
    tB2=b2t(fsN,gLr,Th1r,Th2r,Hys,avr,max(1,round(ttt/median(diff(t)))),t);     % RSRP-B2 (healthy, fires)
    for c=1:nCong
      lteCong=lteClean-congDrops(c);                                            % congestion: SINR down, RSRP up
      for k=1:4
        HO=brahc_controller_v3(t,servClean,lteCong,tB2,P,[],armSet{k});          % single congested target
        succ=ismember(HO.outcome,{'SUCCESS','REDIRECT'});
        ss(u,k,c)=double(succ); rr(u,k,c)=rlfHO(HO,servClean,Qout,T310,t);
      end
    end
  end
  for k=1:4, for c=1:nCong, RLF{k,c,d}=fin(rr(:,k,c)); SUC{k,c,d}=fin(ss(:,k,c)); end, end
  fprintf('  dep %2d done\n',d);
end

fprintf('\n Congestion (no attacker): HO-success / RLF per controller (cluster mean)\n');
fprintf('  SINR-drop |');
for k=1:4, fprintf(' %-13s |',armName{k}); end, fprintf('\n');
rows={};
for c=1:nCong
  fprintf('   %2g dB    |',congDrops(c));
  for k=1:4, [ms,~,~]=hb(squeeze(SUC(k,c,:)),nBoot); [mr,~,~]=hb(squeeze(RLF(k,c,:)),nBoot);
    fprintf(' S%4.0f%% R%4.0f%% |',100*ms,100*mr); rows(end+1,:)={congDrops(c),armName{k},100*ms,100*mr}; %#ok<AGROW>
  end
  fprintf('\n');
end
% false-intervention cost = full RLF - reactive RLF at each congestion level
fprintf('\n False-intervention cost (full RLF - reactive RLF, paired cluster 90%% CI):\n');
costRows={};
for c=1:nCong
  dR=paired(squeeze(RLF(4,c,:)),squeeze(RLF(1,c,:)),nBoot);
  fprintf('   %2g dB : %+5.1f pp [%+.1f,%+.1f]\n',congDrops(c),100*dR.m,100*dR.lo,100*dR.hi);
  costRows(end+1,:)={congDrops(c),100*dR.m,100*dR.lo,100*dR.hi}; %#ok<AGROW>
end
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts');
writetable(cell2table(rows,'VariableNames',{'congDrop_dB','controller','success_pct','rlf_pct'}),fullfile(out,'EXP62_congestion.csv'));
writetable(cell2table(costRows,'VariableNames',{'congDrop_dB','false_interv_pp','lo','hi'}),fullfile(out,'EXP62_false_intervention.csv'));
R=struct('rows',{rows},'cost',{costRows});
fprintf(['\n Read: at 0 dB (no congestion) all controllers agree. As congestion drives the target into [0,3] dB,\n'...
    ' if full RLF rises ABOVE reactive, the module is holding/skipping a usable-but-congested target and causing\n'...
    ' RLF reactive avoids -- that gap is the false-intervention cost to report and bound. Saved EXP62.\n']);
end

% ===== helpers (shared with exp58) =======================================
function d=paired(A,B,nBoot)
A=A(:); B=B(:); keep=~cellfun(@isempty,A)&~cellfun(@isempty,B); A=A(keep); B=B(keep); Dn=numel(A);
if Dn<2, d=struct('m',NaN,'lo',NaN,'hi',NaN); return; end
dd=zeros(Dn,1); for k=1:Dn, dd(k)=mean(A{k}(:))-mean(B{k}(:)); end
m=mean(dd); bs=zeros(nBoot,1); for b=1:nBoot, rs=randi(Dn,Dn,1); bs(b)=mean(dd(rs)); end
q=quantile(bs,[.05 .95]); d=struct('m',m,'lo',q(1),'hi',q(2));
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
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end %#ok<DEFNU>
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); Dn=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if Dn<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(Dn,Dn,1); vals=[]; for d=rs.', g=grp{d}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
