function [iRE_W, meta] = apply_rf_attack_relevel(mask, totalReceivedPower_dBm, ...
    occupiedBandwidth_Hz, jammerCenterFrequency_Hz)
% APPLY_RF_ATTACK_RELEVEL  Flat-AWGN jammer PSD integrated per measured RE.
% The total received jammer power is specified at the UE antenna.
% Partial overlap is integrated separately for every measurement RE.
validateattributes(totalReceivedPower_dBm,{'numeric'},{'scalar','real','finite'});
validateattributes(occupiedBandwidth_Hz,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(jammerCenterFrequency_Hz,{'numeric'},{'scalar','real','finite','positive'});
assert(isfield(mask,'frequency_Hz') && isfield(mask,'deltaF_Hz'));
f=mask.frequency_Hz(:);
df=mask.deltaF_Hz;
psd_dBmHz=totalReceivedPower_dBm-10*log10(occupiedBandwidth_Hz);
psd_WHz=10.^((psd_dBmHz-30)/10);
lo=f-df/2; hi=f+df/2;
jLo=jammerCenterFrequency_Hz-occupiedBandwidth_Hz/2;
jHi=jammerCenterFrequency_Hz+occupiedBandwidth_Hz/2;
overlapHz=max(0,min(hi,jHi)-max(lo,jLo));
iRE_W=psd_WHz.*overlapHz;
meta=struct();
meta.totalReceivedPower_dBm=totalReceivedPower_dBm;
meta.occupiedBandwidth_Hz=occupiedBandwidth_Hz;
meta.centerFrequency_Hz=jammerCenterFrequency_Hz;
meta.psd_dBmHz=psd_dBmHz;
meta.overlapHz=overlapHz;
meta.hitMask=overlapHz>0;
meta.numHitRE=nnz(meta.hitMask);
meta.numMaskRE=numel(f);
meta.iRE_dBm=toDbm(iRE_W);
meta.isWaveformLevel=false;
end
function d=toDbm(w)
d=-Inf(size(w)); q=w>0; d(q)=10*log10(w(q))+30;
end
