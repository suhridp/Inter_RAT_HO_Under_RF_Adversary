function traj = w2_boundary_trajectory(cfg, ueId, opts)
% W2_BOUNDARY_TRAJECTORY  Cohort-B controlled edge-straddling path for PING-PONG.
% The UE starts at a strong NR cell centre, moves radially OUTWARD across the
% NR->LTE B2 edge (one legitimate fall to LTE), dwells briefly past the edge,
% then REVERSES and moves back INWARD to strong NR (one legitimate return) --
% a single symmetric there-and-back crossing along the SAME radial.
%
% On the CLEAN channel, hysteresis (B2 entry 12 / leave 14 dB) + minTimeOfStay
% make this at most ONE NR->LTE and ONE LTE->NR, so the clean ping-pong count
% should sit near zero -- the controlled baseline Cohort A (pure-outward) lacks.
% An RF attack that depresses the serving NR near the edge induces EXCESS
% NR<->LTE oscillation (ping-pong). Deterministic and reproducible per ueId.
%
%   traj = w2_boundary_trajectory(cfg, ueId, opts)
%   opts.speed_mps    radial speed on each leg      (default 8)
%   opts.ring         start ring                    (default = outer ring)
%   opts.startInset_m metres outward of cell centre to start (default 15)
%   opts.dwellFrac    fraction of sim spent dwelling at the turn (default 0.15)
%   opts.reach_m      max outward reach from start  (default: speed*tOut, i.e.
%                     the UE travels at `speed` for the whole out-leg)
%
% Geometry matches w2_forward_trajectory (radial-outward main lobe) so the two
% cohorts share the identical cell assignment and start cell per ueId; only the
% radial PROFILE differs (triangular out-dwell-in vs. monotone out).
% -------------------------------------------------------------------------
if nargin < 3, opts = struct(); end
w = cfg.w2; C = w.nrCellPos_m; ring = w.nrCellRing;
ctr = mean(C,1);
targetRing = getdef(opts,'ring', max(ring));
cand = find(ring == targetRing);
cellIdx = cand(mod(ueId-1, numel(cand)) + 1);          % assign UE to a cell by id
p0  = C(cellIdx,:);
dir = p0 - ctr; if norm(dir) < 1e-6, dir = [1 0]; end
dir = dir / norm(dir);                                 % radially outward unit vector

inset     = getdef(opts,'startInset_m', 15);
v         = getdef(opts,'speed_mps', 8);
dwellFrac = getdef(opts,'dwellFrac', 0.15);
% per-id realization jitter (seeded) -- distinct realizations per ueId
if ~isfield(opts,'jitter') || isempty(opts.jitter) || ~isequal(opts.jitter,false)
    rs = RandStream('mt19937ar','Seed', mod(ueId*2654435761,2^31));
    v = v + (rand(rs)-0.5)*1.0; inset = inset + (rand(rs)-0.5)*6;
    dwellFrac = min(0.30, max(0.05, dwellFrac + (rand(rs)-0.5)*0.10));
    th = (rand(rs)-0.5)*deg2rad(16);
    dir = ([cos(th) -sin(th); sin(th) cos(th)]*dir(:)).';
end

t  = cfg.simTime.timeVector(:); N = numel(t); dt = cfg.simTime.dt_s;
t0 = t(1); T = t(end) - t(1);
tOut   = (1 - dwellFrac)/2 * T;                        % out-leg duration
tDwell = dwellFrac * T;                                % dwell at the turn
reach  = getdef(opts,'reach_m', v*tOut);               % max outward displacement
pStart = p0 + inset*dir;                               % start in the main lobe

% --- triangular radial arc-length profile s(t): 0 -> reach -> dwell -> 0 ---
tau = t - t0;
s   = zeros(N,1); vmag = zeros(N,1);                   % signed radial speed
for n = 1:N
    x = tau(n);
    if x <= tOut                                        % outbound leg
        s(n)    = reach * (x / tOut);
        vmag(n) = + reach / tOut;
    elseif x <= tOut + tDwell                           % dwell at the edge
        s(n)    = reach;
        vmag(n) = 0;
    else                                                % inbound (return) leg
        y = x - (tOut + tDwell);
        s(n)    = reach * max(0, 1 - y/tOut);
        if y <= tOut, vmag(n) = - reach / tOut; else, vmag(n) = 0; end
    end
end

pos = pStart + s*dir;                                   % N x 2 (s is Nx1, dir 1x2)

traj = struct();
traj.time_s             = t;
traj.position_m         = pos;
traj.distanceTraveled_m = cumsum([0; abs(diff(s))]);    % path length along the radial
traj.speed_mps          = v;
traj.velocity_mps       = vmag*dir;                     % N x 2, sign flips on return
traj.realizationId      = ueId;
traj.mobilityModel      = 'boundary_there_and_back';
traj.startCell          = cellIdx;
traj.heading            = dir;
traj.turnTime_s         = t0 + tOut + tDwell/2;         % nominal apex (for diagnostics)
traj.reach_m            = reach;
end
function v = getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
