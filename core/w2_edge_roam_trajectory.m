function traj = w2_edge_roam_trajectory(cfg, ueId, opts)
% W2_EDGE_ROAM_TRAJECTORY  Non-monotone cell-edge mobility (reviewer caveat E/I fix).
% -------------------------------------------------------------------------
% The forward/boundary cohorts start at a cell CENTRE and move radially outward,
% giving a monotone serving decay and a single clean B2 crossing -- the MOST
% favourable geometry for escape denial (serving is guaranteed to die while the
% target is jammed). This path instead places the UE in the cell-EDGE annulus
% (~0.55*ISD from a cell centre, a genuine coverage edge) and moves it by a
% GAUSS-MARKOV correlated-mobility process (Liang & Haas, INFOCOM 1999; Camp,
% Boleng & Davies, WCMC 2002) with a mild outward drift and reflecting annulus
% walls. The result:
%   - serving NR SINR FLUCTUATES (approach / recede / RE-ENTRY), it does not
%     decay monotonically -> no manufactured, guaranteed escape window;
%   - the UE spends time at a genuine edge (serving SINR reaches ~ -5..+3 dB,
%     not the +10 dB of the controlled radial path), so the escape is tested
%     against realistic cell-edge geometry;
%   - some UEs recover (serving re-enters good coverage) and never need to
%     escape at all -> the population RLF is no longer geometry-manufactured.
% Deterministic & reproducible per ueId. Same field contract as
% w2_forward_trajectory, so w2_build_multicell_env consumes it unchanged.
%
%   traj = w2_edge_roam_trajectory(cfg, ueId, opts)
%   opts.speed_mps   mean speed          (default 15)
%   opts.alpha       GM memory 0..1      (default 0.75; higher = smoother)
%   opts.ring        start ring          (default outer ring)
%   opts.startR_m    start radius from cell centre (default 0.55*ISD)
%   opts.rMin_m/rMax_m  roam annulus walls (default 0.25*ISD / 0.95*ISD)
%   opts.jitter=false  reproduce the mean path with no per-id realization noise
% -------------------------------------------------------------------------
if nargin < 3, opts = struct(); end
w = cfg.w2; C = w.nrCellPos_m; ring = w.nrCellRing; ctr = mean(C,1);
targetRing = getdef(opts,'ring', max(ring));
cand = find(ring == targetRing);
cellIdx = cand(mod(ueId-1, numel(cand)) + 1);          % assign UE to a cell by id
p0 = C(cellIdx,:);
rad = p0 - ctr; if norm(rad) < 1e-6, rad = [1 0]; end
rad = rad / norm(rad);                                 % radially outward unit vector

isd    = w.isd_m;
v0     = getdef(opts,'speed_mps', 15);
alpha  = getdef(opts,'alpha', 0.75);                   % Gauss-Markov memory
rMin   = getdef(opts,'rMin_m', 0.25*isd);              % inner wall (re-entry to good coverage)
rMax   = getdef(opts,'rMax_m', 0.95*isd);              % outer wall (deep edge)
startR = getdef(opts,'startR_m', 0.55*isd);            % start genuinely at the edge
sSig   = getdef(opts,'speedSigma_mps', 2.0);           % GM speed driving noise
hSig   = getdef(opts,'headSigma_deg', 35);             % GM heading driving noise

doJit = ~(isfield(opts,'jitter') && isequal(opts.jitter,false));
rs = RandStream('mt19937ar','Seed', mod(ueId*2654435761,2^31));
th0 = atan2(rad(2),rad(1));
if doJit
    v0     = v0 + (rand(rs)-0.5)*2.0;                  % mean speed +-1 m/s
    startR = startR + (rand(rs)-0.5)*0.20*isd;         % start radius +-0.1*ISD
    th0    = th0 + (rand(rs)-0.5)*deg2rad(50);          % initial heading spread
end
hSig = deg2rad(hSig);

t = cfg.simTime.timeVector(:); N = numel(t); dt = cfg.simTime.dt_s;
pos = zeros(N,2); vel = zeros(N,2);
pos(1,:) = p0 + startR*rad;
sp = v0; hd = th0;
for n = 2:N
    rv = pos(n-1,:) - p0; rNow = norm(rv);
    if rNow < 1e-6, rv = rad; rNow = startR; end
    outAng = atan2(rv(2), rv(1));                       % radially-outward from the start cell
    tgtAng = outAng;                                   % mean heading drifts outward (escape pressure)
    if rNow > rMax, tgtAng = outAng + pi;              % reflect inward at the deep-edge wall -> RE-ENTRY
    elseif rNow < rMin, tgtAng = outAng; end           % push back out at the inner wall
    % Gauss-Markov heading: circular blend of current heading and the target, + driving noise
    hd = atan2( alpha*sin(hd) + (1-alpha)*sin(tgtAng), ...
                alpha*cos(hd) + (1-alpha)*cos(tgtAng) ) + sqrt(1-alpha^2)*hSig*randn(rs);
    % Gauss-Markov speed about the per-UE mean
    sp = alpha*sp + (1-alpha)*v0 + sqrt(1-alpha^2)*sSig*randn(rs);
    sp = min(max(sp, 3), 30);
    pos(n,:) = pos(n-1,:) + (sp*dt)*[cos(hd) sin(hd)];
    vel(n,:) = sp*[cos(hd) sin(hd)];
end

traj = struct();
traj.time_s             = t;
traj.position_m         = pos;
traj.distanceTraveled_m = cumsum([0; hypot(diff(pos(:,1)), diff(pos(:,2)))]);
traj.speed_mps          = v0;
traj.velocity_mps       = vel;
traj.realizationId      = ueId;
traj.mobilityModel      = 'edge_roam_gauss_markov';
traj.startCell          = cellIdx;
traj.heading            = rad;
end
function v = getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
