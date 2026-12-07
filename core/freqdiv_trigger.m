function [sinrBand, sinrComb, meta] = freqdiv_trigger(cfg, ue, jamPower_dBm, jamBW_Hz, jamMask, nSub)
% FREQDIV_TRIGGER  Frequency-diverse target measurement (Defence Method 3).
% ------------------------------------------------------------------------
% Replaces the RSRP-invariance ASSUMPTION with a frequency-selectivity PROPERTY
% tied to attacker cost. The target SINR is measured on several sub-bands (CRS
% REs at different carrier offsets). A narrowband jammer (centered on the
% carrier) overlaps only the central sub-band and leaves edge sub-bands clean;
% the trigger uses the BEST sub-band, so a narrowband jammer cannot suppress the
% escape. To beat it the attacker must go broadband (higher power, more
% detectable) -- the cost-escalation the paper argues, now made a trigger
% property rather than an assumption about RSRP.
%
% cfg,ue        : config and w2_build_multicell_env output (uses ue.lteRSRP_dBm).
% jamPower_dBm  : total received LTE-band jammer power (-Inf disables).
% jamBW_Hz      : jammer occupied bandwidth (narrow -> edges survive).
% jamMask       : [N x 1] logical on/off (default all-on).
% nSub          : number of contiguous frequency sub-bands to split the CRS REs
%                 into (frequency-diversity ORDER; default 3). Higher order =>
%                 narrower bands => an edge band stays clean against a wider
%                 jammer, forcing the attacker broader.
% sinrBand      : [N x M] per-sub-band LTE RS-SINR under the attack.
% sinrComb      : [N x 1] frequency-diverse trigger quantity = max over sub-bands.
% ------------------------------------------------------------------------
if nargin<6 || isempty(nSub), nSub=3; end
N=numel(ue.lteRSRP_dBm); if nargin<5||isempty(jamMask), jamMask=true(N,1); end
jamMask=double(logical(jamMask(:)));
fc  = cfg.lte.frequency_GHz*1e9;
NF  = cfg.noise.noiseFigure_dB;
frac= cfg.lte.referenceSignal.rsAllocationFraction;
base= crs_re_mask(fc, cfg.lte.numRB, cfg.lte.referenceSignal.pci);
df  = base.deltaF_Hz; nRE = base.nRE;
Nlte_W = 10.^((-174+NF+10*log10(df)-30)/10);
evm2=0; if isfield(cfg,'impairments')&&isfield(cfg.impairments,'evm')&&cfg.impairments.evm.enabled, evm2=cfg.impairments.evm.lte^2; end

Plte = 10.^((ue.lteRSRP_dBm(:)-30)/10);         % total received (W)
Sre  = Plte*(frac/nRE);                         % desired per-RE (W)
% Partition the ACTUAL CRS REs into M contiguous frequency sub-bands (do NOT
% shift REs off-carrier). A jammer centered on the carrier with bandwidth jamBW
% hits the central sub-band(s); outer sub-bands survive if they lie beyond
% jamBW/2. M is set by numel(offsets_Hz) for interface compatibility.
f = base.frequency_Hz(:); M=max(2,round(nSub));
edges = linspace(min(f)-1, max(f)+1, M+1);
sinrBand=zeros(N,M);
for m=1:M
    sel = f>edges(m) & f<=edges(m+1);
    if ~any(sel), sinrBand(:,m)=10*log10(Sre./(Nlte_W+evm2*Sre)); continue; end
    sub=base; sub.frequency_Hz=f(sel);
    jamRE=0;
    if isfinite(jamPower_dBm)
        iRE=apply_rf_attack_relevel(sub, jamPower_dBm, jamBW_Hz, fc);  % jammer centered on carrier
        jamRE=mean(iRE);                         % mean interference on this sub-band's REs
    end
    denom = Nlte_W + evm2*Sre + jamRE*jamMask;   % [N x 1]
    sinrBand(:,m)=10*log10(Sre./denom);
end
sinrComb=max(sinrBand,[],2);                     % frequency-diverse: best sub-band
meta=struct('nSubBands',M,'jamBW_Hz',jamBW_Hz,'carrier_Hz',fc);
end
