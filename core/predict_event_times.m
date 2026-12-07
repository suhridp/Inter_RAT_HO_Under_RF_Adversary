function [pB2, tPredML] = predict_event_times(model, nrRSRP, lteRSRP, servSINR, lteSINR, t, aL3, gapP, gapDly, pThresh)
% PREDICT_EVENT_TIMES  Run the trained event predictor (train_event_predictor) over a UE
% trace and return the per-time B2-event probability and the predicted B2 time (FIX-12).
% ------------------------------------------------------------------------
% Reconstructs the SAME features used in training: [NR_RSRP, LTE_RSRP, NR_SINR(L3),
% LTE_SINR(L3+gapped)], windows of H history, normalised by model.normalization, and runs
% the saved dlnetwork. pB2(n) = P(the B2 entry condition is sustained-for-TTT within the
% next K samples | history ending at n). tPredML = first time pB2 crosses pThresh (the
% predictive early-warning), Inf if never.
%
%   [pB2,tPredML] = predict_event_times(model,nrRSRP,lteRSRP,servSINR,lteSINR,t,aL3,gapP,gapDly,0.5)
% ------------------------------------------------------------------------
if nargin<10||isempty(pThresh), pThresh=0.5; end
H=model.H; mu=model.normalization.mu(:); sg=model.normalization.sg(:);
nrS=l3_filter(servSINR,aL3); lte0=l3_filter(lteSINR,aL3); lteG=inter_rat_meas_gap(lte0,t,gapP,0,gapDly);
lteG(~isfinite(lteG))=min(lte0);
S=[nrRSRP(:), lteRSRP(:), nrS(:), lteG(:)];            % [N x 4], same channel order as training
N=size(S,1); ns=N-H+1;
X=zeros(4,ns,H,'single');
for i=1:ns, X(:,i,:)=reshape(S(i:i+H-1,:).',[4 1 H]); end
Xn=(single(X)-reshape(single(mu),4,1,1))./reshape(single(sg),4,1,1);
Y=predict(model.net, dlarray(Xn,'CBT')); Y=double(gather(extractdata(Y))); Y=Y(:).';   % [1 x ns]
% align: window i ends at sample H+i-1 -> probability valid at that time
pB2=nan(N,1); pB2(H:N)=Y;
tPredML=Inf; idx=find(pB2>=pThresh,1,'first'); if ~isempty(idx), tPredML=t(idx); end
end
