function [G_dBi, A_dB] = antenna_gain_38901(az_deg, el_deg, opts)
% ANTENNA_GAIN_38901  3GPP TR 38.901 (v16+) Table 7.3-1 antenna-element pattern.
% -------------------------------------------------------------------------
% Single-element directional gain for a sectorised base station (and, reused, a
% directional attacker). Implements the standard model exactly:
%
%   Horizontal : A_H(phi)   = -min[ 12 (phi / phi_3dB)^2 , A_max ]
%   Vertical   : A_V(theta) = -min[ 12 ((theta - tilt) / theta_3dB)^2 , SLA_v ]
%   Combined   : A(phi,theta) = -min[ -(A_H + A_V) , A_max ]
%   Element    : G(phi,theta) = G_E,max + A(phi,theta)        [dBi]
%
% with the Table 7.3-1 defaults phi_3dB = theta_3dB = 65 deg, A_max = SLA_v = 30 dB,
% and G_E,max = 8 dBi (3-sector macro element). Azimuth phi and elevation theta are
% measured RELATIVE TO THE SECTOR BORESIGHT (phi=theta=0 at boresight); electrical
% downtilt is `tilt` (deg, positive = tilt down). Inputs may be arrays (same size).
%
%   [G, A] = antenna_gain_38901(az_deg, el_deg)                 % defaults
%   [G, A] = antenna_gain_38901(az_deg, el_deg, struct('tilt_deg',10,'Gmax_dBi',8))
% opts fields (all optional): phi3_deg(65), theta3_deg(65), Amax_dB(30),
%   SLAv_dB(30), Gmax_dBi(8), tilt_deg(0).
%
% Returns element gain G_dBi and the directional attenuation A_dB (<= 0).
% Reference: 3GPP TR 38.901 Table 7.3-1. For an omnidirectional sanity check set
% phi3/theta3 huge and Gmax=0 -> G ~ 0 dBi everywhere.
% -------------------------------------------------------------------------
if nargin < 3, opts = struct(); end
phi3  = getdef(opts,'phi3_deg',   65);
th3   = getdef(opts,'theta3_deg', 65);
Amax  = getdef(opts,'Amax_dB',    30);
SLAv  = getdef(opts,'SLAv_dB',    30);
Gmax  = getdef(opts,'Gmax_dBi',   8);
tilt  = getdef(opts,'tilt_deg',   0);

phi   = wrap180(az_deg);                         % fold azimuth to [-180,180]
theta = el_deg;                                  % elevation relative to boresight

A_H = -min(12*(phi ./ phi3).^2, Amax);
A_V = -min(12*((theta - tilt) ./ th3).^2, SLAv);
A_dB  = -min(-(A_H + A_V), Amax);
G_dBi = Gmax + A_dB;
end

% ============================ locals =====================================
function y = wrap180(x)
y = mod(x + 180, 360) - 180;
end
function v = getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
