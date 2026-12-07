function PL_dB = umi_los_pathloss(d2D_m, fc_GHz, hBS_m, hUT_m, hE_m)
% UMI_LOS_PATHLOSS
% -------------------------------------------------------------------------
% Calculate TR 38.901 UMi Street Canyon LOS path loss.
%
% Model:
%   3GPP TR 38.901, UMi Street Canyon, LOS
%
% The implementation uses the effective antenna heights and breakpoint
% distance defined by the model.
%
% INPUTS
%   d2D_m  : 2-D transmitter-receiver distance [m]
%   fc_GHz : carrier frequency [GHz]
%   hBS_m  : base-station antenna height [m]
%   hUT_m  : user-terminal antenna height [m]
%   hE_m   : effective environment height [m]
%
% OUTPUT
%   PL_dB  : path loss [dB]
%
% MODELING STATUS
%   [D] 3GPP-derived implementation
%
% IMPORTANT
%   This function implements path loss only. It does not include:
%       - shadow fading
%       - small-scale fading
%       - antenna gains
%       - beamforming gain
%       - penetration loss
%       - interference
%       - receiver noise
%
% Those effects are handled separately.
%
% -------------------------------------------------------------------------

%% Input validation

validateattributes(d2D_m, ...
    {'numeric'}, ...
    {'real','finite','positive'}, ...
    mfilename, 'd2D_m');

validateattributes(fc_GHz, ...
    {'numeric'}, ...
    {'real','finite','positive'}, ...
    mfilename, 'fc_GHz');

validateattributes(hBS_m, ...
    {'numeric'}, ...
    {'real','finite','positive'}, ...
    mfilename, 'hBS_m');

validateattributes(hUT_m, ...
    {'numeric'}, ...
    {'real','finite','positive'}, ...
    mfilename, 'hUT_m');

validateattributes(hE_m, ...
    {'numeric'}, ...
    {'real','finite','positive'}, ...
    mfilename, 'hE_m');

%% Effective antenna heights

hBS_prime_m = hBS_m - hE_m;
hUT_prime_m = hUT_m - hE_m;

if hBS_prime_m <= 0
    error(['Effective BS height must be positive. ', ...
           'Check hBS_m and hE_m.']);
end

if hUT_prime_m <= 0
    error(['Effective UT height must be positive. ', ...
           'Check hUT_m and hE_m.']);
end

%% Convert 2-D distance to 3-D distance

d3D_m = sqrt( ...
    d2D_m.^2 + ...
    (hBS_m - hUT_m).^2);

%% Breakpoint distance

% TR 38.901 UMi breakpoint:
%
%   d'_BP = 4 h'_BS h'_UT fc / c
%
% where:
%   h'_BS = hBS - hE
%   h'_UT = hUT - hE
%
% and c is the speed of light.

c_mps = 299792458;

dBP_m = ...
    4 .* ...
    hBS_prime_m .* ...
    hUT_prime_m .* ...
    (fc_GHz * 1e9) ./ ...
    c_mps;

%% Model applicability check

% TR 38.901 UMi models use a minimum 2-D distance of 10 m.
%
% We do NOT silently clamp the input here. The caller should either:
%   1. generate trajectories that remain within the model domain, or
%   2. explicitly decide how to handle an out-of-domain point.
%
% This makes accidental use of the model outside its stated domain
% visible during debugging.

if any(d2D_m(:) < 10)
    error(['UMi LOS path-loss model called with d2D < 10 m. ', ...
           'Keep the trajectory within the model applicability domain ', ...
           'or explicitly handle the boundary in the scenario generator.']);
end

%% Path-loss equations

% First LOS region:
%
% PL1 = 32.4
%       + 21 log10(d3D)
%       + 20 log10(fc)
%
% Second LOS region:
%
% PL2 = 32.4
%       + 40 log10(d3D)
%       + 20 log10(fc)
%       - 9.5 log10(dBP^2 + (hBS-hUT)^2)
%
% Frequencies are expressed in GHz in the equations.

PL1_dB = ...
    32.4 ...
    + 21 .* log10(d3D_m) ...
    + 20 .* log10(fc_GHz);

PL2_dB = ...
    32.4 ...
    + 40 .* log10(d3D_m) ...
    + 20 .* log10(fc_GHz) ...
    - 9.5 .* log10( ...
        dBP_m.^2 + ...
        (hBS_m - hUT_m).^2);

%% Select breakpoint region

PL_dB = PL1_dB;

idxAboveBreakpoint = d2D_m > dBP_m;

PL_dB(idxAboveBreakpoint) = ...
    PL2_dB(idxAboveBreakpoint);

%% Final validation

if any(~isfinite(PL_dB(:)))
    error('UMi LOS path-loss calculation produced non-finite values.');
end

end