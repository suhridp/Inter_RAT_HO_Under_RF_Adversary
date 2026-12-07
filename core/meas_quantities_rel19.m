function Q = meas_quantities_rel19(sinr_dB, rsrp_dBm, Nrb)
% MEAS_QUANTITIES_REL19  Standardized NR / E-UTRA measurement quantities.
% ------------------------------------------------------------------------
% Maps a per-sample SINR trace and an (attack-invariant, signal-only) RSRP
% trace to the three standardized trigger quantities an inter-RAT Event B2
% can be configured on:
%
%   RSRP  : TS 38.215 (SS-RSRP) / TS 36.214 (E-UTRA RSRP). Signal-only in our
%           model => INVARIANT to a jammer that only raises the SINR denominator.
%   SINR  : TS 38.215 (SS-SINR) / TS 36.214 (RS-SINR). Attack-sensitive.
%   RSRQ  : TS 38.215 (SS-RSRQ) / TS 36.214 (RSRQ) = N * RSRP / RSSI. With RSSI
%           = S + I + N, in SINR terms  RSRQ = N * SINR/(SINR+1)  (dB, monotone
%           in SINR), so a jammer that raises RSSI depresses RSRQ. Attack-sensitive.
%
% This is the single source of truth for the RSRQ mapping (run_exp26 inlines
% the same expression; it will be refactored to call this).
%
%   Q = meas_quantities_rel19(sinr_dB, rsrp_dBm)         % Nrb = 52 default
%   Q = meas_quantities_rel19(sinr_dB, rsrp_dBm, Nrb)
%
% sinr_dB : [N x C] SINR traces (dB).
% rsrp_dBm: [N x C] RSRP traces (dBm); if empty, Q.RSRP is returned as NaN.
% Nrb     : number of RBs in the RSRQ measurement bandwidth (constant dB offset).
% Q       : struct with fields RSRP, RSRQ, SINR, each [N x C] (dB / dBm).
% ------------------------------------------------------------------------
if nargin < 3 || isempty(Nrb), Nrb = 52; end
sinr_dB = double(sinr_dB);
sinr_lin = 10.^(sinr_dB/10);
Q = struct();
Q.SINR = sinr_dB;
Q.RSRQ = 10*log10(Nrb) + 10*log10( sinr_lin ./ (sinr_lin + 1) );   % N*SINR/(SINR+1), dB
if nargin < 2 || isempty(rsrp_dBm)
    Q.RSRP = nan(size(sinr_dB));
else
    Q.RSRP = double(rsrp_dBm);
end
Q.Nrb = Nrb;
end
