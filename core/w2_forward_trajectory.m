function traj = w2_forward_trajectory(cfg, ueId, opts)
% W2_FORWARD_TRAJECTORY  Cohort-A controlled coverage-edge path: the UE starts at
% a strong NR cell centre and moves radially OUTWARD (away from the cluster
% centroid, i.e. into the edge cell's main lobe) so its serving NR SINR
% degrades monotonically and crosses the NR->LTE B2 edge ONCE, with no return.
% Deterministic and reproducible per ueId. Produces the fields
% w2_build_multicell_env needs.
%
%   traj = w2_forward_trajectory(cfg, ueId, opts)
%   opts.speed_mps   constant speed (default 10)
%   opts.ring        which ring to start from (default = outer ring, max)
%   opts.startInset_m start this many metres OUTWARD of the cell centre so the
%                     UE begins clearly in the main lobe (default 15)
%
% Rationale: a radial-outward path from an outer-ring cell keeps the UE in that
% cell's (outward-facing) main lobe while it leaves coverage, giving a clean
% single NR->LTE fallback. No waypoints, no inter-cell churn.
% -------------------------------------------------------------------------
if nargin < 3, opts = struct(); end
w = cfg.w2; C = w.nrCellPos_m; ring = w.nrCellRing;
ctr = mean(C,1);
targetRing = getdef(opts,'ring', max(ring));
cand = find(ring == targetRing);
cellIdx = cand(mod(ueId-1, numel(cand)) + 1);          % assign UE to a cell by id
p0 = C(cellIdx,:);
dir = p0 - ctr; if norm(dir) < 1e-6, dir = [1 0]; end
dir = dir / norm(dir);                                 % radially outward

inset = getdef(opts,'startInset_m', 15);
v     = getdef(opts,'speed_mps', 10);
% --- per-id realization jitter (seeded): makes each ueId a DISTINCT realization
%     so training/eval sets can be disjoint and N UEs are N trajectories, not a
%     few cell-determined repeats. Small, so the coverage-edge character holds.
%     opts.jitter=false reproduces the deterministic path.
if ~isfield(opts,'jitter') || isempty(opts.jitter) || ~isequal(opts.jitter,false)
    rs = RandStream('mt19937ar','Seed', mod(ueId*2654435761,2^31));
    v     = v + (rand(rs)-0.5)*1.0;                    % speed +-0.5 m/s
    inset = inset + (rand(rs)-0.5)*6;                  % start +-3 m along the radial
    th = (rand(rs)-0.5)*deg2rad(16);                   % heading +-8 deg
    dir = ([cos(th) -sin(th); sin(th) cos(th)]*dir(:)).';
end
t = cfg.simTime.timeVector(:); N = numel(t); dt = cfg.simTime.dt_s;
pStart = p0 + inset*dir;                                % just outside the cell centre, main lobe
pos = pStart + (0:N-1).'*(v*dt) .* dir;                % straight radial-outward line

traj = struct();
traj.time_s = t;
traj.position_m = pos;
traj.distanceTraveled_m = (0:N-1).'*(v*dt);
traj.speed_mps = v;
traj.velocity_mps = [zeros(1,2); repmat(v*dir, N-1, 1)];
traj.realizationId = ueId;
traj.mobilityModel = 'forward_coverage_edge';
traj.startCell = cellIdx;
traj.heading = dir;
end
function v = getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
