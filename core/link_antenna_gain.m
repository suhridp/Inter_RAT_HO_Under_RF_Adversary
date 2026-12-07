function G_dBi = link_antenna_gain(txPos_m, txHeight_m, boresightAz_deg, rxPos_m, rxHeight_m, antOpts)
% LINK_ANTENNA_GAIN  Per-sample TX antenna gain on a BS<->UE (or jammer<->UE/cell)
%                    link, from 2-D geometry + boresight + downtilt.
% -------------------------------------------------------------------------
% Wraps antenna_gain_38901 (TR 38.901 Table 7.3-1) with the azimuth/elevation
% computed from positions, so the single-link and multi-cell builders share one
% definition. The transmitter sits at txPos_m (2-D) and height txHeight_m, with
% its sector boresight pointing at azimuth boresightAz_deg (deg, 0 = +x, CCW); the
% receiver(s) are rxPos_m (Mx2) at rxHeight_m.
%
%   az  = atan2(ry-ty, rx-tx) - boresightAz           (folded to [-180,180])
%   el  = atan2(txHeight - rxHeight, d2D)              (deg; +ve = RX below TX)
%   G   = antenna_gain_38901(az, el, antOpts)          (downtilt via antOpts.tilt_deg)
%
% el is the depression angle of the RX seen from the TX; with a positive electrical
% downtilt (antOpts.tilt_deg, default 10) the vertical pattern peaks at el=tilt, so
% nearer UEs (larger depression) sit closer to the main lobe. Returns G_dBi [Mx1].
%
%   G = link_antenna_gain([0 0], 10, 0, uePos, 1.5, struct('tilt_deg',10,'Gmax_dBi',8))
% antOpts is passed straight to antenna_gain_38901 (phi3_deg, theta3_deg, Amax_dB,
% SLAv_dB, Gmax_dBi, tilt_deg). An omnidirectional link is antOpts.Gmax_dBi=0 with
% huge beamwidths (or just add a constant elsewhere).
% -------------------------------------------------------------------------
if nargin < 6, antOpts = struct(); end
rxPos_m = reshape(rxPos_m, [], 2);
dx = rxPos_m(:,1) - txPos_m(1);
dy = rxPos_m(:,2) - txPos_m(2);
d2D = max(hypot(dx, dy), 1.0);                       % >=1 m guard
az = atan2d(dy, dx) - boresightAz_deg;               % azimuth off boresight
el = atan2d(txHeight_m - rxHeight_m, d2D);           % depression angle (deg)
G_dBi = antenna_gain_38901(az, el, antOpts);
end
