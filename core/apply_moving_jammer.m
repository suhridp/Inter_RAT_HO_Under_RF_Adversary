function sinrMove_dB = apply_moving_jammer(sinrClean_dB, sinrPeak_dB, g)
% APPLY_MOVING_JAMMER  Exact time-varying attacked SINR for a MOBILE jammer.
% ------------------------------------------------------------------------
% A jammer adds linearly to the SINR denominator, so with the clean SINR (jammer
% off) and the peak-attacked SINR (jammer at its closest, full power), the attacked
% SINR for any instantaneous linear power ratio g(t)=P_jam(t)/P_peak is EXACT:
%
%   1/SINR(t) = 1/SINR_clean + g(t) * ( 1/SINR_peak - 1/SINR_clean )
%
% This needs only TWO engine calls (clean + peak) and no engine change. g(t) comes
% from moving_jammer (the geometry).
%
% sinrClean_dB, sinrPeak_dB : [N x 1] clean and peak-attacked SINR (dB), same trace.
% g                         : [N x 1] linear power ratio to peak, in [0,1].
% sinrMove_dB               : [N x 1] moving-jammer attacked SINR (dB).
% ------------------------------------------------------------------------
sinrClean_dB=sinrClean_dB(:); sinrPeak_dB=sinrPeak_dB(:); g=g(:);
ic = 10.^(-sinrClean_dB/10);                 % 1/SINR_clean (linear)
ip = 10.^(-sinrPeak_dB/10);                  % 1/SINR_peak  (linear)
inv = ic + g.*(ip - ic);                     % 1/SINR(t)
inv = max(inv, 1e-12);
sinrMove_dB = -10*log10(inv);
end
