function out = coordinated_jam_detect(RSRP, SINR, t, p)
% COORDINATED_JAM_DETECT  Network-side jammer detector (Defence Method 1).
% ------------------------------------------------------------------------
% Separates malicious jamming from benign congestion -- the gap the per-UE
% monitor (ICM/D0) cannot close -- by exploiting a limitation the attacker
% CANNOT escape: it runs ONE blind global schedule, so a band jammer makes many
% INDEPENDENT UEs show the healthy-RSRP + collapsed-SINR signature SIMULTANEOUSLY.
% Benign congestion is load-driven and per-UE independent, so the flagged
% fraction never synchronises. The statistic is the cross-UE flagged fraction
% among eligible (healthy-RSRP) UEs, tested for sustained exceedance.
%
% INPUTS
%   RSRP, SINR : [N x U] target-band measurements, N samples x U UEs (dB / dBm).
%   t          : [N x 1] time (s).
%   p          : struct with fields (defaults in brackets)
%                .healthyRSRP_dBm [-67] RSRP above which the target is "present"
%                .collapseSINR_dB [3]   SINR below which the target reads "jammed"
%                .fracThresh      [0.5]  flagged-fraction that signals coordination
%                .winSec          [0.32] sustained-exceedance window (>= TTT)
% OUTPUT
%   out.frac       [N x 1] flagged fraction among eligible UEs
%   out.detected   logical, true if a coordinated jam is declared
%   out.tDetect_s  first detection time (Inf if none)
%   out.peakFrac   max sustained flagged fraction
% ------------------------------------------------------------------------
if nargin<4, p=struct(); end
hR = gd(p,'healthyRSRP_dBm',-67); cS = gd(p,'collapseSINR_dB',3);
win = gd(p,'winSec',0.32);
U = size(RSRP,2);
minElig = gd(p,'minElig', max(5, ceil(0.4*U)));   % need enough eligible UEs to judge synchrony
excess  = gd(p,'excessMargin',0.35);              % frac must exceed the marginal rate by this
absFloor= gd(p,'absFloor',0.85);                  % and clear this absolute level
t=t(:); N=numel(t); dt=median(diff(t)); need=max(1,round(win/dt));

flag     = (RSRP>=hR) & (SINR<=cS);   % [N x U] healthy-RSRP + collapsed-SINR
eligible = (RSRP>=hR);                % target looks present for this UE
elig_n   = sum(eligible,2);
frac     = sum(flag,2) ./ max(1,elig_n);
frac(elig_n==0) = 0;

% Per-UE MARGINAL collapse rate among its eligible samples: a blind GLOBAL
% jammer drives the instantaneous co-collapse fraction to ~1, far ABOVE this
% marginal; independent congestion fluctuates AROUND it. The discriminator is
% excess synchrony, not the raw fraction.
perUE = zeros(1,U);
for u=1:U
    e=eligible(:,u); if any(e), perUE(u)=mean(flag(e,u)); end
end
marginal = mean(perUE);               % expected fraction if collapses were independent
thr = max(absFloor, marginal + excess);

run=0; tDet=Inf; peak=0; det=false;
for n=1:N
    hot = (frac(n)>=thr) && (elig_n(n)>=minElig);   % synchronous AND enough evidence
    if hot, run=run+1; else, run=0; end
    if run>=need
        det=true; if ~isfinite(tDet), tDet=t(n); end
        peak=max(peak, min(frac(max(1,n-need+1):n)));
    end
end
out=struct('frac',frac,'detected',det,'tDetect_s',tDet,'peakFrac',peak, ...
           'marginal',marginal,'thr',thr);
end

function v=gd(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
