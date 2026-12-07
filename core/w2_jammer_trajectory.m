function jam = w2_jammer_trajectory(cfg, seed, opts)
% W2_JAMMER_TRAJECTORY  Roaming, uniform-speed RF adversary (new mobile threat model).
% -------------------------------------------------------------------------
% A SINGLE mobile emitter traverses the NR cluster at a constant (uniform) speed,
% on the same mobility scale as the UEs. It is NOT co-located with any UE and NOT
% an oracle: it simply moves. Its interference at any UE is GEOMETRIC -- received
% power = EIRP - UMi-LOS path loss(jammer_pos(t) -> ue_pos(t)) -- so its footprint
% is FINITE at any finite EIRP (far UEs are effectively untouched) and emerges from
% physics, not from an on/off mask. Unbounded budget = the EIRP is swept without a
% cap; a larger EIRP widens the footprint at the cost of being louder/detectable.
%
% Default path: a constant-velocity chord across the cluster (enter on the bounding
% circle, aim through a random point near the centroid, exit the far side). This is
% the "roaming, finite-footprint" adversary. Deterministic per seed.
%
%   jam = w2_jammer_trajectory(cfg, seed, opts)
%   opts.speed_mps   uniform jammer speed (default 15; sweep over the UE speed set)
%   opts.height_m    jammer antenna height (default 1.5, ground-level mobile)
%   opts.model       'chord' (default) | 'patrol' (back-and-forth across centroid)
%
% Fields match the UE trajectory contract (time_s, position_m [N x 2], speed_mps).
% -------------------------------------------------------------------------
if nargin < 3, opts = struct(); end
w = cfg.w2; C = w.nrCellPos_m; ctr = mean(C,1);
Rcl = w.isd_m * (w.nRings + 0.5);                      % cluster bounding radius
t = cfg.simTime.timeVector(:); N = numel(t); dt = cfg.simTime.dt_s;
v   = getdef(opts,'speed_mps', 15);
hJ  = getdef(opts,'height_m', 1.5);
mdl = getdef(opts,'model', 'chord');

rs = RandStream('mt19937ar','Seed', mod(seed*2654435761, 2^31));
thIn  = 2*pi*rand(rs);
entry = ctr + Rcl*[cos(thIn) sin(thIn)];               % entry on the bounding circle
aim   = ctr + (rand(rs,1,2)-0.5)*0.5*Rcl;              % traverse through the interior
dir   = aim - entry; if norm(dir) < 1e-6, dir = [1 0]; end
dir   = dir / norm(dir);

switch lower(mdl)
    case 'patrol'
        % back-and-forth across the cluster diameter through the centroid
        span = 2*Rcl; s = zeros(N,1);
        for n = 1:N
            x = mod((n-1)*v*dt, 2*span); if x > span, x = 2*span - x; end
            s(n) = x - Rcl;                             % -Rcl .. +Rcl
        end
        pos = ctr + s*dir;
    otherwise                                           % 'chord'
        pos = entry + (0:N-1).'*(v*dt) .* dir;
end

jam = struct();
jam.time_s     = t;
jam.position_m = pos;
jam.speed_mps  = v;
jam.height_m   = hJ;
jam.seed       = seed;
jam.model      = mdl;
jam.entry_m    = entry;
jam.heading    = dir;
end
function v = getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
