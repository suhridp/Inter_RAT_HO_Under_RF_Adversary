function R = run_exp71clean_debug(opts)
% RUN_EXP71CLEAN_DEBUG  Pins what exp71's ~20% clean escape-RLF actually IS, by
% replicating exp71's clean escape arm EXACTLY (same uid base 710000, same speeds,
% same RSRP-B2 (F0) trigger, same armsOff=struct('A2',0,'A3',0), same rlfHO) and
% dumping the per-UE outcome breakdown + the servKilled flag + the RSRP-vs-SINR
% trigger offset. This resolves the exp71(20%) vs exp99(0%) discrepancy.
%
%   R = run_exp71clean_debug(struct('nDep',6,'nUEPerDep',25))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');   % exp71 default seed
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',6); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);     % EXACT exp71 default
aL3=0.1294; aL3gap=0.242; gapP=0.080; gapDly=0.006;
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t)); needT=max(1,round(ttt/dt));
cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false; Qout=P.Qout_dB; T310=P.T310_s;
armsOff=struct('A2',0,'A3',0);                              % EXACT exp71 armsOff (no D0 field)
oc=containers.Map('KeyType','char','ValueType','double');
nRLF=0; nServKill=0; nTrig=0; off1=[]; rlfList=[];
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=710000+1000*d;   % EXACT exp71 uid base
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    servClean=nrC(:,sc); lteClean=lteC; nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    tClean=trig(servClean,lteClean,aL3,aL3gap,gapP,gapDly,t,Th1,Th2,Hys,ttt); if ~isfinite(tClean), continue; end
    ix=find(t>=tClean,1,'first');
    fsR=l3_filter(nrRSRP,aL3); [gLr,avr,~,smr]=inter_rat_meas_gap(lteRSRP,t,gapP,0,gapDly); gLr=l3_gapfilt(gLr,smr,aL3gap);
    Th1r=fsR(ix)+Hys+1e-6; Th2r=gLr(ix)-Hys-1e-6; tB2=b2t(fsR,gLr,Th1r,Th2r,Hys,avr,needT,t);
    nTrig=nTrig+1; if isfinite(tB2), off1(end+1)=1e3*(tB2-tClean); end %#ok<AGROW>
    HO=brahc_controller_v3(t,servClean,lteClean,tB2,P,[],armsOff);
    sk=isfinite(sustained_lt(servClean,Qout,T310,t)); if sk, nServKill=nServKill+1; end
    r=double(strcmp(HO.outcome,'RLF') || (~ismember(HO.outcome,{'SUCCESS','REDIRECT'}) && sk));
    if r>0, nRLF=nRLF+1; rlfList(end+1,:)=[uid, double(isfinite(tB2)), 1e3*(tB2-tClean), double(sk)]; end %#ok<AGROW>
    key=HO.outcome; if ~ischar(key), key='?'; end
    if isKey(oc,key), oc(key)=oc(key)+1; else, oc(key)=1; end
  end
end
fprintf('== EXP-71 CLEAN-ARM DEBUG (exact replica) ==\n');
fprintf(' triggered clean UEs: %d\n', nTrig);
fprintf(' clean escape-RLF rate: %.1f%% (%d of %d)\n', 100*nRLF/max(1,nTrig), nRLF, nTrig);
fprintf(' serving reached Qout in clean (servKilled): %d of %d (%.1f%%)\n', nServKill, nTrig, 100*nServKill/max(1,nTrig));
fprintf(' RSRP-B2 vs SINR-B2 offset: median %+.0f ms, max %+.0f ms, %%(tB2=Inf): %.0f%%\n', ...
    median(off1), max(off1), 100*mean(~isfinite([off1 Inf*ones(1,nTrig-numel(off1))])) );
fprintf('\n brahc_controller_v3 clean outcome breakdown:\n');
ks=keys(oc); for i=1:numel(ks), fprintf('   %-10s : %d (%.1f%%)\n', ks{i}, oc(ks{i}), 100*oc(ks{i})/max(1,nTrig)); end
if ~isempty(rlfList)
  fprintf('\n First few RLF UEs [uid, tB2finite, tB2-tClean ms, servKilled]:\n'); disp(rlfList(1:min(8,size(rlfList,1)),:));
end
fprintf('\n DIAGNOSIS: if servKilled>0%% -> the LATE RSRP trigger lets serving reach Qout before the late handover\n');
fprintf(' completes (real RTI do-no-harm cost). If outcome is mostly HOF with servKilled=0 -> the late trigger\n');
fprintf(' misses the target window (clean HOF). Either way the ~20%% is REAL and config-specific (RSRP-B2 F0),\n');
fprintf(' distinct from the SINR-B2 2x2 (exp48) 0%%; label both by trigger config and report the RSRP-F0 floor.\n');
R=struct('cleanRLF_pct',100*nRLF/max(1,nTrig),'servKilled_pct',100*nServKill/max(1,nTrig),'medOffset_ms',median(off1),'outcomes',{oc});
end

% ===== helpers (exact exp71 copies) =====================================
function tt=trig(serv,lte,aL3,aL3gap,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,aL3gap);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function tt=b2t(Ms,Mn,Th1,Th2,Hys,av,need,t)
Ms=Ms(:); Mn=Mn(:); av=logical(av(:)); entry=(Ms+Hys<Th1)&(Mn-Hys>Th2)&av; run=0; tt=Inf;
for n=1:numel(t), if entry(n), run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
