function shadowFading_dB = correlated_shadow_fading( ...
    cfg, ...
    distance2D_m, ...
    sigma_dB, ...
    correlationDistance_m, ...
    trajectoryDistance_m, ...
    rngSeed)
% CORRELATED_SHADOW_FADING
% -------------------------------------------------------------------------
% Generate a zero-mean spatially correlated Gaussian shadow-fading
% realization.
%
% CORRELATION MODEL
% -------------------------------------------------------------------------
%
%       R(Delta_d) = exp(-Delta_d / d_corr)
%
% For equally spaced samples, this can be generated exactly as a
% stationary AR(1) process:
%
%       X_n = rho X_(n-1) + sqrt(1-rho^2) sigma Z_n
%
% with
%
%       rho = exp(-Delta_d / d_corr)
%
% This implementation also supports non-uniform spatial sample spacing by
% calculating rho independently for each step.
%
% MODELING STATUS
% -------------------------------------------------------------------------
% [S] Exponential spatial autocorrelation is the correlation structure
%     used by TR 38.901 shadow-fading modeling.
%
% [A] The AR(1) recursion is an implementation of that correlation
%     structure, not a claim that TR 38.901 mandates an AR(1) generator.
%
% [A] The caller determines whether different RAT links use independent
%     shadow-fading realizations.
%
% INPUTS
% -------------------------------------------------------------------------
% cfg
%       Master configuration. Used for optional validation only.
%
% distance2D_m
%       2-D BS-UE distance vector.
%
% sigma_dB
%       Shadow-fading standard deviation in dB.
%
% correlationDistance_m
%       Spatial correlation distance in metres.
%
% trajectoryDistance_m
%       Cumulative distance travelled by the UE.
%
% rngSeed
%       Seed for the independent random realization.
%
% OUTPUT
% -------------------------------------------------------------------------
% shadowFading_dB
%       Zero-mean spatially correlated Gaussian shadow fading.
%
% -------------------------------------------------------------------------

%% ========================================================================
% 1. VALIDATION
% ==========================================================================

if nargin < 6
    error( ...
        ['correlated_shadow_fading requires cfg, distance2D_m, ', ...
         'sigma_dB, correlationDistance_m, trajectoryDistance_m, ', ...
         'and rngSeed.']);
end

if ~isstruct(cfg)
    error('cfg must be a structure.');
end

distance2D_m = distance2D_m(:);
trajectoryDistance_m = trajectoryDistance_m(:);

if isempty(distance2D_m)

    shadowFading_dB = zeros(0,1);

    return;

end

if numel(distance2D_m) ~= ...
        numel(trajectoryDistance_m)

    error( ...
        'distance2D_m and trajectoryDistance_m must have equal lengths.');

end

if ~isscalar(sigma_dB) || ...
        ~isfinite(sigma_dB) || ...
        sigma_dB < 0

    error( ...
        'sigma_dB must be a finite non-negative scalar.');

end

if ~isscalar(correlationDistance_m) || ...
        ~isfinite(correlationDistance_m) || ...
        correlationDistance_m <= 0

    error( ...
        'correlationDistance_m must be a positive finite scalar.');

end

if ~isscalar(rngSeed) || ...
        ~isfinite(rngSeed)

    error( ...
        'rngSeed must be a finite scalar.');

end

%% ========================================================================
% 2. BASIC DISTANCE VALIDATION
% ==========================================================================

if any(~isfinite(distance2D_m))

    error( ...
        'distance2D_m contains non-finite values.');

end

if any(~isfinite(trajectoryDistance_m))

    error( ...
        'trajectoryDistance_m contains non-finite values.');

end

%% ========================================================================
% 3. CHECK MONOTONIC TRAJECTORY DISTANCE
% ==========================================================================

deltaDistance_m = ...
    diff(trajectoryDistance_m);

tolerance = ...
    max(1e-10, 1e-10 * max(1, max(abs(trajectoryDistance_m))));

if any(deltaDistance_m < -tolerance)

    error( ...
        ['trajectoryDistance_m must be monotonically non-decreasing ', ...
         'for spatial shadow-fading generation.']);

end

% Remove tiny numerical negative values.

deltaDistance_m(deltaDistance_m < 0) = 0;

%% ========================================================================
% 4. INITIALIZE RANDOM STREAM
% ==========================================================================

stream = ...
    RandStream( ...
        'mt19937ar', ...
        'Seed', ...
        double(rngSeed));

N = ...
    numel(trajectoryDistance_m);

shadowFading_dB = ...
    zeros(N,1);

%% ========================================================================
% 5. INITIAL SAMPLE
% ==========================================================================

%
% Starting the process from N(0,sigma^2) makes the process stationary from
% the first sample rather than artificially forcing shadow fading to zero.
%

if sigma_dB == 0

    shadowFading_dB(:) = 0;

    return;

end

shadowFading_dB(1) = ...
    sigma_dB * randn(stream);

%% ========================================================================
% 6. SPATIALLY CORRELATED RECURSION
% ==========================================================================

for n = 2:N

    deltaD = ...
        deltaDistance_m(n-1);

    %% --------------------------------------------------------------------
    % Exponential spatial correlation
    % ---------------------------------------------------------------------

    rho = ...
        exp(-deltaD / correlationDistance_m);

    % Guard against tiny numerical excursions.
    rho = ...
        min(max(rho, 0), 1);

    %% --------------------------------------------------------------------
    % Stationary Gaussian recursion
    % ---------------------------------------------------------------------

    innovationStd = ...
        sigma_dB * sqrt(max(0, 1 - rho^2));

    innovation = ...
        innovationStd * randn(stream);

    shadowFading_dB(n) = ...
        rho * shadowFading_dB(n-1) ...
        + innovation;

end

%% ========================================================================
% 7. NUMERICAL VALIDATION
% ==========================================================================

if any(~isfinite(shadowFading_dB))

    error( ...
        'Generated shadow fading contains non-finite values.');

end

%% ========================================================================
% 8. OPTIONAL METADATA VALIDATION
% ==========================================================================

if isfield(cfg, 'channel') && ...
        isfield(cfg.channel, 'shadowFadingSigma_dB')

    configuredSigma = ...
        cfg.channel.shadowFadingSigma_dB;

    if abs(configuredSigma - sigma_dB) > 1e-12

        warning( ...
            ['Function sigma_dB (%.6f) differs from ', ...
             'cfg.channel.shadowFadingSigma_dB (%.6f).'], ...
            sigma_dB, ...
            configuredSigma);

    end

end

end