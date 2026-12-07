function model = train_event_predictor_arch(nGroups, maxEpochs, savePath, horizonK, arch)
% TRAIN_EVENT_PREDICTOR_ARCH  Architecture-parameterised event predictor for the
% prediction-demotion generality study (reviewer caveat #4). IDENTICAL pipeline to
% train_event_predictor (same data, same seeds, same deployment split, same target,
% same training budget) -- ONLY the layer graph changes. This isolates whether the
% "prediction = reactive under attack" demotion is GRU-specific or architecture-
% invariant. Supported arch: 'gru' (baseline), 'lstm', 'bilstm', 'tcn', 'transformer'.
%
% TARGET (unchanged): given H=10 x 40 ms of 4-channel history
% (nrRSRP, lteRSRP, nrSINR_L3, lteSINR_L3gap), predict
%   P( Event-B2 entry becomes sustained-for-TTT within the next K=10 samples ).
% Binary cross-entropy, Adam, deployment-level 70/15/15 split, z-scored on train,
% evaluated vs a persistence baseline. Precision m.prec is the quantity exp85 feeds
% to the demotion harness.
%
%   model = train_event_predictor_arch(150,30,path,10,'lstm')
% ------------------------------------------------------------------------
if nargin<1||isempty(nGroups),  nGroups=150; end
if nargin<2||isempty(maxEpochs), maxEpochs=30; end
if nargin<4||isempty(horizonK),  horizonK=10; end
if nargin<5||isempty(arch),      arch='gru'; end
arch=lower(arch);
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
root=fileparts(mfilename('fullpath')); art=fullfile(root,'artifacts');
if ~exist(art,'dir'), mkdir(art); end

H=10; K=horizonK; aL3=0.1294; gapP=0.080; gapDly=0.006; hidden=32; batch=128; lr=2e-3;
if nargin<3||isempty(savePath), savePath=fullfile(art,sprintf('event_predictor_%s_K%d.mat',arch,K)); end
fprintf('train_event_predictor_arch[%s]: horizon K=%d (%.0f ms), hidden=%d\n', arch, K, K*40, hidden);
Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); Nn=numel(t); dt=median(diff(t));
need=max(1,round(ttt/dt)); load=cfg.w2.loadActivityFloor*ones(nC,1);
speeds=[8 10 12.5 15 17.5 20]; types={'forward','boundary'};   % active-file trajectories only

% --- 1. dataset (IDENTICAL seeds to the GRU baseline) --------------------
fprintf('  generating %d groups...\n', nGroups);
Xc=cell(nGroups,1); Yc=cell(nGroups,1); gid=cell(nGroups,1);
for grp=1:nGroups
    rng(1000+grp,'twister'); typ=types{mod(grp-1,numel(types))+1}; sp=speeds(mod(grp-1,numel(speeds))+1);
    switch typ
        case 'forward',  tr=w2_forward_trajectory(cfg,grp,struct('speed_mps',sp));
        otherwise,       tr=w2_boundary_trajectory(cfg,grp,struct('speed_mps',sp));
    end
    ue=w2_build_multicell_env(cfg,tr,grp);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf);
    [~,sc]=max(nrC(1,:));
    nrRSRP=ue.nrRSRP_dBm(:,sc); lteRSRP=ue.lteRSRP_dBm(:);
    nrS=l3_filter(nrC(:,sc),aL3); lteS0=l3_filter(lteC,aL3);
    lteS=inter_rat_meas_gap(lteS0,t,gapP,0,gapDly); lteS(~isfinite(lteS))=min(lteS0);
    Smat=[nrRSRP, lteRSRP, nrS, lteS];
    entry=(nrS+Hys<Th1)&(lteS-Hys>Th2);
    b2active=false(Nn,1); run=0;
    for n=1:Nn, if entry(n), run=run+1; else, run=0; end, b2active(n)=run>=need; end
    ns=Nn-H-K+1; Xg=zeros(4,ns,H,'single'); Yg=zeros(1,ns,'single');
    for i=1:ns
        nn=H+i-1; Xg(:,i,:)=reshape(Smat(nn-H+1:nn,:).',[4 1 H]); Yg(i)=any(b2active(nn+1:nn+K));
    end
    Xc{grp}=Xg; Yc{grp}=Yg; gid{grp}=grp*ones(ns,1);
    if mod(grp,30)==0, fprintf('    %d/%d groups\n',grp,nGroups); end
end
X=cat(2,Xc{:}); Y=cat(2,Yc{:}); groupId=cat(1,gid{:});
fprintf('  dataset: %d windows, event prevalence %.3f\n', size(X,2), mean(Y));

% --- 2. deployment-level split + z-score on train (IDENTICAL seed) -------
rng(12345,'twister'); gp=randperm(nGroups);
nTr=round(0.70*nGroups); nVa=round(0.15*nGroups);
trG=gp(1:nTr); vaG=gp(nTr+1:nTr+nVa); teG=gp(nTr+nVa+1:end);
isTr=ismember(groupId,trG); isVa=ismember(groupId,vaG); isTe=ismember(groupId,teG);
mu=mean(X(:,isTr,:),[2 3]); sg=std(X(:,isTr,:),0,[2 3]); sg(sg<1e-6)=1;
nz=@(A)(A-mu)./sg;
Xtr=nz(X(:,isTr,:)); Ytr=Y(isTr); Xva=nz(X(:,isVa,:)); Yva=Y(isVa); Xte=nz(X(:,isTe,:)); Yte=Y(isTe);

% --- 3. build the chosen architecture + train (same loop/budget) ---------
layers=build_arch(arch,hidden);
net=dlnetwork(layers);
rng(170217,'twister'); avgG=[]; avgSq=[]; it=0; nTrw=size(Xtr,2);
best=struct('brier',Inf,'epoch',0,'net',net);
for ep=1:maxEpochs
    perm=randperm(nTrw);
    for s=1:batch:nTrw
        idx=perm(s:min(s+batch-1,nTrw));
        Z=dlarray(single(Xtr(:,idx,:)),'CBT'); Tt=single(Ytr(idx));
        [~,grad]=dlfeval(@eventLoss,net,Z,Tt);
        it=it+1; [net,avgG,avgSq]=adamupdate(net,grad,avgG,avgSq,it,lr);
    end
    Yp=predictP(net,Xva); br=mean((Yp-Yva).^2);
    fprintf('  [%s] epoch %2d | val Brier %.4f\n', arch, ep, br);
    if br<best.brier, best.brier=br; best.epoch=ep; best.net=net; end
end
net=best.net;

% --- 4. held-out TEST metrics (precision is what exp85 consumes) ---------
Pte=predictP(net,Xte);
Bte=double(Xte(3,:,end))*sg(3)+mu(3); persP=double(Bte(:).' < (Th1-Hys));
m=evalMetrics(Pte,Yte); mp=evalMetrics(persP,Yte);
fprintf('\n [%s] TEST (n=%d, event rate %.3f): Brier %.4f | precision %.3f recall %.3f F1 %.3f | AUC %.3f\n',...
    arch, numel(Yte), mean(Yte), m.brier, m.prec, m.rec, m.f1, m.auc);
fprintf(' [%s] persistence: precision %.3f recall %.3f F1 %.3f\n', arch, mp.prec, mp.rec, mp.f1);

% --- 5. save with provenance --------------------------------------------
model=struct('net',net,'arch',arch,'bestEpoch',best.epoch,'bestValBrier',best.brier, ...
   'inputChannels',{{'nrRSRP','lteRSRP','nrSINR_L3','lteSINR_L3gap'}},'H',H,'K',K, ...
   'normalization',struct('mu',mu(:).','sg',sg(:).'), ...
   'thresholds',struct('Th1',Th1,'Th2',Th2,'Hys',Hys,'ttt',ttt), ...
   'test',m,'persistence',mp, ...
   'provenance',struct('nGroups',nGroups,'nWindows',size(X,2),'eventPrevalence',mean(Y), ...
       'matlab',version,'createdAt',char(datetime('now'))));
save(savePath,'model','-v7.3');
fprintf(' Saved %s\n', savePath);
end

% ===== architecture zoo (only this function differs by arch) =============
function layers = build_arch(arch, hidden)
switch arch
    case 'gru'
        layers=[sequenceInputLayer(4,'Name','in'); gruLayer(hidden,'OutputMode','last','Name','gru'); ...
                fullyConnectedLayer(1,'Name','fc'); sigmoidLayer('Name','sig')];
    case 'lstm'
        layers=[sequenceInputLayer(4,'Name','in'); lstmLayer(hidden,'OutputMode','last','Name','lstm'); ...
                fullyConnectedLayer(1,'Name','fc'); sigmoidLayer('Name','sig')];
    case 'bilstm'   % bidirectional LSTM (Graves & Schmidhuber 2005); reads the window both ways
        layers=[sequenceInputLayer(4,'Name','in'); bilstmLayer(hidden,'OutputMode','last','Name','bilstm'); ...
                fullyConnectedLayer(1,'Name','fc'); sigmoidLayer('Name','sig')];
    case 'tcn'   % causal dilated 1-D conv stack (Bai et al. 2018), dilations 1/2/4
        layers=[sequenceInputLayer(4,'Name','in'); ...
                convolution1dLayer(3,hidden,'Padding','causal','DilationFactor',1,'Name','c1'); ...
                layerNormalizationLayer('Name','n1'); reluLayer('Name','r1'); ...
                convolution1dLayer(3,hidden,'Padding','causal','DilationFactor',2,'Name','c2'); ...
                layerNormalizationLayer('Name','n2'); reluLayer('Name','r2'); ...
                convolution1dLayer(3,hidden,'Padding','causal','DilationFactor',4,'Name','c3'); ...
                layerNormalizationLayer('Name','n3'); reluLayer('Name','r3'); ...
                globalAveragePooling1dLayer('Name','gap'); ...
                fullyConnectedLayer(1,'Name','fc'); sigmoidLayer('Name','sig')];
    case 'transformer'  % 1x1 conv embedding + multi-head self-attention block
        layers=[sequenceInputLayer(4,'Name','in'); ...
                convolution1dLayer(1,hidden,'Name','embed'); ...
                selfAttentionLayer(4,hidden,'Name','attn'); ...
                layerNormalizationLayer('Name','ln'); reluLayer('Name','r'); ...
                globalAveragePooling1dLayer('Name','gap'); ...
                fullyConnectedLayer(1,'Name','fc'); sigmoidLayer('Name','sig')];
    otherwise
        error('train_event_predictor_arch:arch','unknown arch "%s" (gru|lstm|bilstm|tcn|transformer)',arch);
end
end

% ===== shared helpers (identical to the GRU baseline) ===================
function [loss,grad]=eventLoss(net,X,T)
Y=forward(net,X); Y=max(min(Y,1-1e-7),1e-7);
loss=-mean(T.*log(Y)+(1-T).*log(1-Y),'all');
grad=dlgradient(loss,net.Learnables);
end
function p=predictP(net,X)
Y=predict(net,dlarray(single(X),'CBT')); p=double(gather(extractdata(Y))); p=p(:).';
end
function m=evalMetrics(p,y)
yhat=p>=0.5; tp=sum(yhat&y); fp=sum(yhat&~y); fn=sum(~yhat&y);
m.brier=mean((p-y).^2); m.prec=tp/max(1,tp+fp); m.rec=tp/max(1,tp+fn);
m.f1=2*m.prec*m.rec/max(1e-9,m.prec+m.rec); m.auc=aucroc(p,y);
end
function a=aucroc(p,y)
y=logical(y); np=sum(y); nn=sum(~y); if np==0||nn==0, a=NaN; return; end
[~,ord]=sort(p); r=zeros(size(p)); r(ord)=1:numel(p);
a=(sum(r(y))-np*(np+1)/2)/(np*nn);
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
