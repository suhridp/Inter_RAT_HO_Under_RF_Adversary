function F = l3_filter(M, a, F0)
% L3_FILTER  Layer-3 measurement filtering, TS 38.331 v18.x §5.5.3.2.
% ------------------------------------------------------------------------
% The UE filters the measured quantity before the event-evaluation stage:
%
%     F_n = (1 - a) * F_{n-1} + a * M_n ,      a = 1 / 2^(k/4)
%
% where k = filterCoefficient (IE QuantityConfig) and M_n is the latest
% measurement result received from physical-layer (L1) measurements. The
% clause requires filtering in the SAME domain used to evaluate the reporting
% criteria, i.e. logarithmic (dB / dBm) filtering for RSRP / RSRQ / SINR.
% The filter state is initialised with the first measurement (F_1 = M_1).
%
% NOTE on a (STANDARDS DERIVATION, not a free parameter): TS 38.331 defines the
% per-measurement-result coefficient a = 1/2^(fc/4) for filterCoefficient fc,
% applied once per the nominal 200 ms measurement period. Our engine samples at
% dt = 40 ms (5x faster), so applying the nominal a each sample would over-filter.
% The EFFECTIVE per-sample coefficient that preserves the standard time constant
% is a_eff = 1 - exp(-dt/tau), tau = -T_nom/ln(1 - a_nom). For the common default
% fc = 4 (a_nom = 0.5, tau = 288.5 ms) at dt = 40 ms this gives a_eff = 0.1294 --
% i.e. the default below IS standard filterCoefficient fc=4, time-constant-matched
% to the 40 ms grid (see l3_alpha_rel19.m). Provenance: [S-derived], not [A].
%
%   F = l3_filter(M)              % default a = 0.1294, F_1 = M_1
%   F = l3_filter(M, a)           % explicit coefficient
%   F = l3_filter(M, a, F0)       % explicit initial state F_0
%
% M  : [N x C] column-wise measurement traces (dB). Each column filtered
%      independently (e.g. one column per cell / per quantity).
% F  : [N x C] L3-filtered traces (dB), same size as M.
% ------------------------------------------------------------------------
if nargin < 2 || isempty(a),  a = 0.1294; end
if a <= 0 || a > 1, error('l3_filter:a','a must be in (0,1], got %g', a); end
M = double(M);
[N, C] = size(M);
F = zeros(N, C);
if nargin < 3 || isempty(F0)
    F(1,:) = M(1,:);                 % F_1 = M_1  (clause initialisation)
    n0 = 2;
else
    F0 = F0(:).';
    if isscalar(F0), F0 = F0*ones(1,C); end
    F(1,:) = (1-a)*F0 + a*M(1,:);
    n0 = 2;
end
for n = n0:N
    F(n,:) = (1-a)*F(n-1,:) + a*M(n,:);
end
end
