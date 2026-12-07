function prx_dBm = jammer_rx_power(eirp_dBm, jamPos, uePos, fc_GHz, jamH, ueH, hE)
% JAMMER_RX_POWER  Per-time received jammer power [N x 1] at a MOVING UE from a
% MOVING jammer, via TR 38.901 UMi Street-Canyon LOS path loss (same umi_los_pathloss
% the environment uses). Generalises attacker_geometry.m to a time-varying tx.
%
%   prx_dBm = jammer_rx_power(eirp_dBm, jamPos, uePos, fc_GHz, jamH, ueH, hE)
%   eirp_dBm : scalar jammer EIRP over the occupied band (unbounded; swept)
%   jamPos   : [N x 2] (or [1 x 2]) jammer position(s) over the time grid
%   uePos    : [N x 2] UE positions over the same grid
%   fc_GHz   : carrier (use NR fc for the NR band, LTE fc for the LTE band)
%   jamH,ueH,hE : jammer / UE / effective-environment heights [m]
%
% Received power is total over the occupied band (not PSD, not per-RE). The 10 m
% UMi minimum 2-D distance is enforced by flooring the separation at 10 m.
% -------------------------------------------------------------------------
uePos = rows2(uePos); jamPos = rows2(jamPos); N = size(uePos,1);
if size(jamPos,1) == 1, jamPos = repmat(jamPos, N, 1); end
d = max(hypot(jamPos(:,1)-uePos(:,1), jamPos(:,2)-uePos(:,2)), 10.0);
PL = zeros(N,1);
for n = 1:N, PL(n) = umi_los_pathloss(d(n), fc_GHz, jamH, ueH, hE); end
prx_dBm = eirp_dBm - PL;
end
function p = rows2(p)
% coerce to N-by-2
if size(p,2) ~= 2 && size(p,1) == 2, p = p.'; end
end
