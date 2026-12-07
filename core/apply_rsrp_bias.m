function rsrpB_dBm = apply_rsrp_bias(rsrp_dBm, Patk_total_dBm, bandOcc_Hz, deltaF_Hz, G_dB, mask)
% APPLY_RSRP_BIAS  Finite-gain RSRP bias from a jammer (§7 keystone made real in the simulator).
% ------------------------------------------------------------------------
% Earlier the simulator held RSRP exactly attack-invariant, which made every RSRP-trigger
% result true-by-construction and CONTRADICTED the §7 derivation. This applies the derived bias:
% a correlation SS-RSRP / RS-SINR estimator suppresses an incoherent jammer by the pilot
% processing gain G, leaving a residual that INFLATES the measured RSRP:
%
%   bias_dB = 10*log10( 1 + (J_RE / S) * 10^(-G/10) ),   J_RE = per-RE jammer power
%
% where J_RE = Patk_total - 10*log10(bandOcc/deltaF) (flat jammer PSD integrated on one RS RE),
% S = the true per-RE RS power (= RSRP, dBm). Bias is NON-NEGATIVE (a blind jammer can only raise
% RSRP, never lower it), applied only while the jammer is on (mask) and present (finite power).
%
%   rsrpB = apply_rsrp_bias(rsrp_dBm, Patk_total_dBm, bandOcc_Hz, deltaF_Hz, G_dB, mask)
%   rsrp_dBm [N x 1] true (geometry) RSRP; Patk_total_dBm scalar received jammer power over the
%   band; G_dB = 10log10(127)=21.03 (NR SSS) or 10log10(400)=26.02 (LTE CRS). mask [N x 1] on/off.
% ------------------------------------------------------------------------
rsrp_dBm=rsrp_dBm(:); N=numel(rsrp_dBm);
if nargin<6 || isempty(mask), mask=true(N,1); end
mask=logical(mask(:));
rsrpB_dBm=rsrp_dBm;
if ~isfinite(Patk_total_dBm), return; end
Jre = Patk_total_dBm - 10*log10(bandOcc_Hz/deltaF_Hz);        % per-RE jammer power [dBm]
ratio_dB = (Jre - rsrp_dBm - G_dB);                           % (J_RE/S)/G, in dB
bias = 10*log10(1 + 10.^(ratio_dB/10));                       % >= 0
rsrpB_dBm(mask) = rsrp_dBm(mask) + bias(mask);
end
