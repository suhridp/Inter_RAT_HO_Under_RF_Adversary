function [trig, entry, leave, meta] = b2_event_rel19(Ms, Mn, Th1, Th2, Hys, t, ttt_s, Ofn, Ocn, availMask)
% B2_EVENT_REL19  Inter-RAT Event B2, TS 38.331 v18.x §5.5.4.9, on L3-filtered
% measurement quantities, with hysteresis + time-to-trigger.
% ------------------------------------------------------------------------
% Event B2 = serving (PCell/PSCell) becomes worse than Thresh1 AND an inter-RAT
% neighbour becomes better than Thresh2:
%
%   Entering (B2-1 & B2-2):  Ms + Hys < Th1   AND   Mn + Ofn + Ocn - Hys > Th2
%   Leaving  (B2-3 | B2-4):  Ms - Hys > Th1    OR   Mn + Ofn + Ocn + Hys < Th2
%
% Ms = L3-filtered serving NR quantity; Mn = L3-filtered E-UTRA neighbour
% quantity (same quantity type as configured); Ofn/Ocn = frequency/cell offsets.
% The UE starts the TTT timer when the entering condition holds and reports only
% if it remains satisfied (leaving condition NOT met) for the whole ttt_s. The
% leaving condition cancels a pending trigger (hysteresis dead-band in between).
%
% For SINR as the quantity with Th1=12, Th2=8, Hys=2 (config_expo1), the entering
% condition reduces to (servSINR < 10) AND (lteSINR > 10) — matching the frozen
% reduction, now with an explicit TTT state machine and a leaving condition.
%
%   [trig, entry, leave, meta] = b2_event_rel19(Ms, Mn, Th1, Th2, Hys, t, ttt_s)
%   [...] = b2_event_rel19(..., Ofn, Ocn, availMask)
%
% Ms, Mn   : [N x 1] L3-filtered serving / neighbour quantity (dB).
% Th1, Th2 : thresholds (dB). Hys : hysteresis (dB, >=0).
% t        : [N x 1] time (s). ttt_s : time-to-trigger (s).
% Ofn, Ocn : neighbour offsets (dB, default 0).
% availMask: [N x 1] logical; samples where the neighbour measurement is
%            unavailable (e.g. before the first inter-RAT gap sample) cannot
%            satisfy the entering condition (default: all available).
% trig     : first time (s) B2 is reported (Inf if never).
% entry    : [N x 1] logical entering condition. leave : [N x 1] leaving condition.
% meta     : struct (needTTT, trigIdx, ttStart).
% ------------------------------------------------------------------------
if nargin < 8  || isempty(Ofn),       Ofn = 0; end
if nargin < 9  || isempty(Ocn),       Ocn = 0; end
if nargin < 10 || isempty(availMask), availMask = true(numel(t),1); end
Ms = Ms(:); Mn = Mn(:); t = t(:); availMask = logical(availMask(:));
N = numel(t); dt = median(diff(t)); needTTT = max(1, round(ttt_s/dt));

Mn_eff = Mn + Ofn + Ocn;
entry = (Ms + Hys < Th1) & (Mn_eff - Hys > Th2) & availMask;
leave = (Ms - Hys > Th1) | (Mn_eff + Hys < Th2);

trig = Inf; trigIdx = NaN; ttStart = NaN; run = 0; running = false;
for n = 1:N
    if ~running
        if entry(n), running = true; run = 1; ttStart = t(n); end
    else
        if leave(n)
            running = false; run = 0; ttStart = NaN;
        else
            run = run + 1;
        end
    end
    if running && run >= needTTT
        trig = t(n); trigIdx = n; break;
    end
end
meta = struct('needTTT',needTTT,'trigIdx',trigIdx,'ttStart',ttStart,'dt',dt);
end
