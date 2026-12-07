function F = l3_gapfilt(Mg, sampleMask, a)
% L3_GAPFILT  L3-filter a gapped-and-held inter-RAT measurement ONLY at fresh gap-sample
% instants (gap cadence), holding the filtered value between samples.
% ------------------------------------------------------------------------
% The inter-RAT (E-UTRA) neighbour is refreshed once per measurement-gap period (MGRP,
% ~80 ms), not every 40 ms. Filtering the 40 ms trace and then gapping (filter-then-gap)
% treats a HELD measurement as a fresh 40 ms update and over-filters. The correct order is
% GAP-THEN-FILTER: gap the raw measurement (inter_rat_meas_gap), then apply the L3 recursion
% only at the fresh-sample instants, with the coefficient derived for the gap cadence
% (fc=4 @ 80 ms -> a = 0.242 = l3_alpha_rel19(4,0.080,0.200)).
%
% Mg         : [N x 1] gapped+held measurement (from inter_rat_meas_gap).
% sampleMask : [N x 1] logical, true where a fresh gap sample lands (inter_rat_meas_gap out).
% a          : L3 coefficient at the gap cadence (default 0.242).
% F          : [N x 1] L3-filtered, held between gap samples (NaN before the first).
% ------------------------------------------------------------------------
if nargin < 3 || isempty(a), a = 0.242; end
Mg = Mg(:); sm = logical(sampleMask(:)); N = numel(Mg);
F = nan(N,1); st = NaN;
for n = 1:N
    if sm(n) && isfinite(Mg(n))
        if isnan(st), st = Mg(n); else, st = (1-a)*st + a*Mg(n); end
    end
    F(n) = st;
end
end
