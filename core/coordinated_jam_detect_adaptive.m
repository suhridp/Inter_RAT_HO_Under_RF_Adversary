function out = coordinated_jam_detect_adaptive(RSRP, SINR, t, cohortId, p)
% COORDINATED_JAM_DETECT_ADAPTIVE  Adaptive (per-cohort) coordinated-interference
% detector -- the answer to a semi-adaptive jammer that DESYNCHRONISES to beat the
% global CID (reviewer caveat #3). A blind global jammer makes ALL UEs collapse
% synchronously, which the global CID catches. An adaptive attacker can thin that
% synchrony only by fragmenting the population into spatially distinct groups
% (each needs its own beam/emitter -- a cost). Within any one group the collapse
% is STILL synchronous, so running the synchrony statistic PER COHORT -- grouped by
% serving cell / sector, which the network already knows -- restores detection.
% The network alarms if ANY cohort shows coordination.
%
% This is coordinated_jam_detect run independently on each cohort's UE columns.
% To evade it the attacker must desynchronise BELOW the cohort (sub-cell) scale,
% which a single per-cell-footprint emitter physically cannot do.
%
% INPUTS
%   RSRP, SINR : [N x U] target-band measurements.
%   t          : [N x 1] time (s).
%   cohortId   : [1 x U] or [U x 1] group label per UE (e.g. serving-cell id).
%   p          : passed through to coordinated_jam_detect (thresholds, window).
% OUTPUT
%   out.detected      logical, true if ANY cohort declares coordination
%   out.tDetect_s     earliest detection across cohorts (Inf if none)
%   out.peakFrac      max sustained within-cohort flagged fraction
%   out.nCohorts      number of cohorts evaluated (with enough eligible UEs)
%   out.nFired        number of cohorts that declared
%   out.perCohort     struct array of each cohort's coordinated_jam_detect result
% ------------------------------------------------------------------------
if nargin<5, p=struct(); end
cohortId=cohortId(:).'; ids=unique(cohortId);
detected=false; tDet=Inf; peak=0; nFired=0; nCoh=0; pc=struct('id',{},'res',{});
for k=1:numel(ids)
    cols = find(cohortId==ids(k));
    if isempty(cols), continue; end
    r = coordinated_jam_detect(RSRP(:,cols), SINR(:,cols), t, p);
    nCoh=nCoh+1; pc(end+1)=struct('id',ids(k),'res',r); %#ok<AGROW>
    peak=max(peak, r.peakFrac);
    if r.detected
        detected=true; nFired=nFired+1; tDet=min(tDet, r.tDetect_s);
    end
end
out=struct('detected',detected,'tDetect_s',tDet,'peakFrac',peak, ...
           'nCohorts',nCoh,'nFired',nFired,'perCohort',pc);
end
