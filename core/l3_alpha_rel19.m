function [a, info] = l3_alpha_rel19(fc, Tsample_s, Tnominal_s)
% L3_ALPHA_REL19  Derive the effective per-sample L3 filter coefficient from a
% STANDARD filterCoefficient, TS 38.331 v18.x §5.5.3.2.
% ------------------------------------------------------------------------
% The standard defines the L3 filter per measurement result as
%     F_n = (1-a) F_{n-1} + a M_n ,   a = 1 / 2^(fc/4)
% where fc = filterCoefficient (IE QuantityConfig, fc in {0,1,2,...,19}) and the
% coefficient is applied once per the NOMINAL measurement period (200 ms).
%
% A system-level simulation that samples faster than 200 ms must not apply the
% nominal a every sample (that would over-filter). The coefficient that PRESERVES
% the standard's smoothing time constant tau at a finer sample period Tsample is
%     tau   = -Tnominal / ln(1 - a_nom) ,  a_nom = 1/2^(fc/4)
%     a_eff = 1 - exp(-Tsample / tau)
% so the EMA reaches the same memory/time-constant as the standard config, just
% evaluated on the finer grid. This makes a_eff a DERIVED standards quantity
% [S-derived], not a free tuning parameter.
%
% For the common default fc = 4 (a_nom = 0.5, tau = 288.5 ms) at Tsample = 40 ms
% this returns a_eff = 0.1294 -- the value used throughout this study.
%
%   a = l3_alpha_rel19(4)                 % fc=4, 40 ms grid, 200 ms nominal -> 0.1294
%   a = l3_alpha_rel19(fc, Tsample_s, Tnominal_s)
%
% fc         : standard filterCoefficient (0..19). fc=0 -> a_nom=1 (no filtering).
% Tsample_s  : simulation sample period (default 0.040).
% Tnominal_s : nominal measurement period the standard a is defined against
%              (default 0.200).
% a          : effective per-sample coefficient in (0,1].
% info       : struct(a_nom, tau_s, fc, Tsample_s, Tnominal_s) for provenance.
% ------------------------------------------------------------------------
if nargin < 2 || isempty(Tsample_s),  Tsample_s  = 0.040; end
if nargin < 3 || isempty(Tnominal_s), Tnominal_s = 0.200; end
if fc < 0, error('l3_alpha_rel19:fc','filterCoefficient fc must be >= 0'); end
a_nom = 1 / 2^(fc/4);
if a_nom >= 1          % fc = 0 -> no filtering (a = 1)
    a = 1; tau = 0;
else
    tau = -Tnominal_s / log(1 - a_nom);
    a   = 1 - exp(-Tsample_s / tau);
end
a = min(1, max(eps, a));
info = struct('a_nom',a_nom,'tau_s',tau,'fc',fc,'Tsample_s',Tsample_s,'Tnominal_s',Tnominal_s);
end
