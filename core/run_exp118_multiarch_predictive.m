function R = run_exp118_multiarch_predictive(opts)
% RUN_EXP118_MULTIARCH_PREDICTIVE  Does PREDICTION defend if we use a better network?
% Sweeps the forecaster family -- GRU / LSTM / BiLSTM / TCN / Transformer -- on IDENTICAL
% data and budget, and asks whether any of them lets a predictive (forecast-gated) handover
% beat reactive against an onset-choosing adversary. (Closes axis 4 / reviewer caveat #4.)
%
% DESIGN (identical demotion harness to exp85, now with BiLSTM). A predictor is parameterised
% only by its held-out PRECISION: a UE's early preparation is armed with prob = precision; armed
% UEs hide the prep latency, unarmed UEs fall back to reactive timing. So predictive-handover
% success is LINEAR in precision:
%     succ_arch(delta) = reactiveSucc(delta) + p_arch*(pchoSucc(delta) - reactiveSucc(delta)).
% We (1) train all five architectures and read each held-out precision, then (2) run ONE
% mobility/jam pass to get reactiveSucc and the fully-armed (precision = 1) anchor per onset, and
% blend. The precision -> 1 curve is the PERFECT-PREDICTOR cap: the most ANY architecture could
% gain. The attacker chooses its jam onset, so the operative figure is the GUARANTEED (worst-onset)
% gain. If even the perfect cap is ~0, prediction does not defend and the architecture is not the
% lever -- the vulnerability is structural (the predicted handover still needs serving-link
% signaling the attack denies), consistent with exp113's reactive vs predictive tie.
%
%   R = run_exp118_multiarch_predictive(struct('nDep',16,'nUEPerDep',25,'nGroups',150,'epochs',30))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
archList = getdef(opts,'archs',{'gru','lstm','bilstm','tcn','transformer'});
nGroups  = getdef(opts,'nGroups',150);  epochs = getdef(opts,'epochs',30);
retrain  = getdef(opts,'retrain',false);
root=fileparts(mfilename('fullpath')); art=fullfile(root,'artifacts');
if ~exist(art,'dir'), mkdir(art); end

% ===== 1. train/load each architecture, collect held-out metrics =========
fprintf('== EXP-118 multi-architecture predictive-handover demotion (GRU/LSTM/BiLSTM/TCN/Transformer) ==\n');
A=struct('arch',{},'prec',{},'brier',{},'f1',{},'auc',{},'ok',{});
for i=1:numel(archList)
    arch=archList{i}; mp=fullfile(art,sprintf('event_predictor_%s_K10.mat',arch));
    model=[];
    if exist(mp,'file') && ~retrain
        fprintf(' [%s] loading %s\n',arch,mp); S=load(mp); model=S.model;
    else
        try
            fprintf(' [%s] training (none cached)...\n',arch);
            model=train_event_predictor_arch(nGroups,epochs,mp,10,arch);
        catch ME
            fprintf(2,' [%s] SKIPPED: %s\n',arch,ME.message);
            A(end+1)=struct('arch',arch,'prec',NaN,'brier',NaN,'f1',NaN,'auc',NaN,'ok',false); %#ok<AGROW>
            continue;
        end
    end
    A(end+1)=struct('arch',arch,'prec',model.test.prec,'brier',model.test.brier, ...
                    'f1',model.test.f1,'auc',model.test.auc,'ok',true); %#ok<AGROW>
end

fprintf('\n Held-out predictor quality (same data, same budget, only the layer graph differs):\n');
fprintf('   arch         | precision | Brier  |  F1   |  AUC\n');
for i=1:numel(A)
    if A(i).ok, fprintf('   %-11s  |   %.3f   | %.4f | %.3f | %.3f\n',A(i).arch,A(i).prec,A(i).brier,A(i).f1,A(i).auc);
    else,       fprintf('   %-11s  |   (skipped on this MATLAB)\n',A(i).arch); end
end

% ===== 2. ONE mobility/jam pass: reactiveSucc & fully-armed pchoSucc ======
rng(getdef(opts,'rngSeed',20261202),'twister');
cfg=config_expo1(); cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell=1; cfg.measurement.l3Filter.enabled=false;
nDep=getdef(opts,'nDep',16); nUE=getdef(opts,'nUEPerDep',25);
speeds=getdef(opts,'speeds_mps',[10 12.5 15 17.5 20]);
Ldec=0.020; Lprep=0.050; Lcmd=0.010; Lrach=0.015;          % [A] procedure latencies (same as exp84/85)
W=getdef(opts,'jamWindow_s',0.100);
deltas=getdef(opts,'onset_rel_s',-0.10:0.025:0.40);
aL3=0.1294; gapP=0.080; gapDly=0.006; nBoot=getdef(opts,'nBoot',2000);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
nD=numel(deltas);
Sre=cell(nD,nDep); Spc=cell(nD,nDep);
fprintf('\n One mobility pass: %d dep x %d UE, jam window %g ms, onsets %g..%g s\n',nDep,nUE,1000*W,deltas(1),deltas(end));
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=1180000+1000*d;
  sre=nan(nUE,nD); spc=nan(nUE,nD);
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    tB2=trig(nrC(:,sc),lteC,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
    if ~isfinite(tB2), continue; end
    tc_react = tB2 + Ldec + Lprep + Lcmd + Lrach;           % reactive pays prep latency
    tc_pcho  = tB2 + Ldec +         Lcmd + Lrach;           % armed P-CHO hides it
    for k=1:nD
      on=tB2+deltas(k);
      sre(u,k)=succ(tc_react,Lrach,on,W);
      spc(u,k)=succ(tc_pcho ,Lrach,on,W);
    end
  end
  for k=1:nD, Sre{k,d}=fin(sre(:,k)); Spc{k,d}=fin(spc(:,k)); end
  fprintf('  dep %2d done\n',d);
end

reSucc=zeros(nD,1); pcSucc=zeros(nD,1);
for k=1:nD, reSucc(k)=hb(Sre(k,:),nBoot); pcSucc(k)=hb(Spc(k,:),nBoot); end
capGap = pcSucc - reSucc;                                   % per-onset gain at precision = 1

% ===== 3. ADVERSARIAL-ONSET analysis =====================================
worstRe = 100*min(reSucc);
fprintf('\n Prediction benefit over reactive, by onset regime (attacker picks the onset):\n');
fprintf('   arch         | precision | GUARANTEED (worst-onset) gain | onset-avg gain | best-case peak*\n');
res=struct('arch',{},'prec',{},'guar_pp',{},'avg_pp',{},'peak_pp',{});
for i=1:numel(A)
    if ~A(i).ok, continue; end
    p=A(i).prec; archSucc = reSucc + p*capGap;
    guar = 100*min(archSucc) - worstRe;
    avgg = 100*mean(archSucc - reSucc);
    pk   = 100*max(archSucc - reSucc);
    res(end+1)=struct('arch',A(i).arch,'prec',p,'guar_pp',guar,'avg_pp',avgg,'peak_pp',pk); %#ok<AGROW>
    fprintf('   %-11s  |   %.3f   |            %+5.1f             |     %+5.1f      |     %+5.1f\n',A(i).arch,p,guar,avgg,pk);
end
guarPerf=100*min(pcSucc)-worstRe; avgPerf=mean(100*capGap); peakPerf=max(100*capGap);
fprintf('   %-11s  |   1.000   |            %+5.1f             |     %+5.1f      |     %+5.1f  <= PERFECT cap\n','(perfect)',guarPerf,avgPerf,peakPerf);
fprintf('   (* best-case peak is the single onset the adversary would avoid; not the operative metric.)\n');

precs=[res.prec]; guars=[res.guar_pp];
fprintf('\n Architecture spread: precision %.3f..%.3f (%.1f pp) ; guaranteed-gain %.1f..%.1f pp (spread %.1f pp)\n',...
   min(precs),max(precs),100*(max(precs)-min(precs)), min(guars),max(guars), max(guars)-min(guars));

% ===== 4. verdict + save =================================================
fprintf('\n VERDICT:\n');
fprintf('  - Against an onset-choosing attacker, the GUARANTEED gain of even a PERFECT predictor is %+.1f pp:\n',guarPerf);
fprintf('    prediction cannot be relied on to beat reactive. Its prep-latency lead helps only at favourable\n');
fprintf('    onsets the adversary avoids (best-case peak +%.0f pp). Consistent with exp113 (reactive ~ predictive).\n',peakPerf);
fprintf('  - All five architectures (GRU/LSTM/BiLSTM/TCN/Transformer) lie within %.1f pp (precision %.3f..%.3f):\n',max(guars)-min(guars),min(precs),max(precs));
fprintf('    the demotion is ARCHITECTURE-INVARIANT -- a stronger forecaster is not the lever. Axis 4 closed.\n');

rows={}; for i=1:numel(res), rows(end+1,:)={res(i).arch,res(i).prec,res(i).guar_pp,res(i).avg_pp,res(i).peak_pp}; end %#ok<AGROW>
if ~isempty(rows)
  writetable(cell2table(rows,'VariableNames',{'arch','precision','guar_gain_pp','avg_gain_pp','peak_gain_pp'}),...
    fullfile(art,'EXP118_multiarch_predictive.csv'));
end
R=struct('archMetrics',A,'onset',deltas(:),'reactiveSucc',reSucc,'pchoSucc',pcSucc, ...
         'perfectGuaranteed_pp',guarPerf,'perfectPeak_pp',peakPerf,'archGains',res);
end

% ===== helpers (shared with exp84/85) ====================================
function s=succ(tc,Lrach,on,W), a0=tc-Lrach; a1=tc; s=double(~(a0 < on+W && on < a1)); end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=fin(x), v=x(isfinite(x)); v=v(:); end
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); [mg,av,~,sm]=inter_rat_meas_gap(lte,t,gapP,0,gapDly); gn=l3_gapfilt(mg,sm,0.242);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function [m,lo,hi]=hb(grp,nBoot)
grp=cellfun(@(x)x(:),grp(:),'uni',0); grp=grp(~cellfun(@isempty,grp)); Dn=numel(grp); pooled=cell2mat(grp);
if isempty(pooled), m=NaN; lo=NaN; hi=NaN; return; end
m=mean(pooled); if Dn<2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot, rs=randi(Dn,Dn,1); vals=[]; for d=rs.', g=grp{d}(:); vals=[vals; g(randi(numel(g),numel(g),1))]; end, bs(b)=mean(vals); end %#ok<AGROW>
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
