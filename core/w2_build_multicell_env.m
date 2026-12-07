function ue = w2_build_multicell_env(cfg, trajArg, ueId)
% W2_BUILD_MULTICELL_ENV  Per-UE, per-cell RSRP for the NR cluster + LTE overlay.
% -------------------------------------------------------------------------
% Reuses the FROZEN single-cell physics (umi_los_pathloss, optional
% correlated_shadow_fading) for every cell, so collapsing to one NR cell with
% shadow off reproduces build_radio_environment exactly (test_w2_env R1).
%
% Returns RSRP only (load-independent). SINR, which depends on the time-
% varying cell load and the attacker, is computed on demand by w2_all_sinr.
%
%   ue = w2_build_multicell_env(cfg, trajCfg, ueId)
%
% ue.time_s        [N x 1]
% ue.position_m    [N x 2]
% ue.nrRSRP_dBm    [N x numNRcells]   best-sector RSRP from every NR cell
% ue.lteRSRP_dBm   [N x 1]            RSRP from the LTE overlay
% ue.ueId
%
% SECTORISATION (v3 reoriented-geometry sensitivity, DEFAULT-PRESERVING):
%   cfg.w2.sectorsPerCell  (default 1) sectors per NR cell.
%     1  : ONE sector per cell, boresight RADIAL-outward from the cluster
%          centroid -- the original frozen behaviour (rim sectors point away
%          from the interior). Reproduces every prior W2 run byte-for-byte.
%     S>1: S sectors per cell at 360/S deg spacing (anchored at the radial
%          direction); the UE is served by the BEST sector (max gain per
%          sample). S = 3 is the standard tri-sector macro site and removes
%          the radial-outward dead-rim artefact. Per-cell serving RSRP = best
%          sector, so the downstream [N x numNRcells] contract is UNCHANGED.
% With cfg.channel.useAntennaPattern = false the gain term is zero and
% sectorsPerCell has no effect (identical to the no-antenna budget).
% -------------------------------------------------------------------------
if nargin < 3, ueId = 1; end
w = cfg.w2;
% accept a prebuilt trajectory struct (roaming W2 UE) or a trajCfg (single-cell)
if isstruct(trajArg) && isfield(trajArg,'position_m')
    traj = trajArg;
else
    traj = generate_trajectory(cfg, trajArg);
end
pos = traj.position_m; t = traj.time_s(:); N = numel(t);
ueH = cfg.ue.height_m; hE = cfg.channel.effectiveEnvironmentHeight_m;

% along-track distance for shadow-fading correlation (match build_radio_environment)
if isfield(traj,'distanceTraveled_m')
    trajDist = traj.distanceTraveled_m(:);
else
    trajDist = cumsum([0; hypot(diff(pos(:,1)), diff(pos(:,2)))]);
end

useSF  = isfield(cfg.channel,'useCorrelatedShadowFading') && cfg.channel.useCorrelatedShadowFading;
useAnt = isfield(cfg.channel,'useAntennaPattern') && cfg.channel.useAntennaPattern;
nSec = 1;
if isfield(w,'sectorsPerCell') && ~isempty(w.sectorsPerCell), nSec = max(1, round(w.sectorsPerCell)); end

% --- NR cells ------------------------------------------------------------
C = w.nrCellPos_m; nC = size(C,1);
nrRSRP = zeros(N, nC);
% inter-site correlated shadowing (TR 38.901): sh_c = sqrt(rho)*common + sqrt(1-rho)*indep.
% rho = cfg.channel.interSiteShadowCorr (default 0 = per-cell independent = frozen behaviour).
rhoSite = 0; shCommon = zeros(N,1);
if useSF && isfield(cfg.channel,'interSiteShadowCorr') && cfg.channel.interSiteShadowCorr > 0
    rhoSite = cfg.channel.interSiteShadowCorr;
    dref = max(hypot(pos(:,1)-mean(C(:,1)), pos(:,2)-mean(C(:,2))), 10.0);
    shCommon = correlated_shadow_fading(cfg, dref, cfg.channel.shadowFadingStd_dB, ...
        cfg.channel.shadowFadingCorrelationDistance_m, trajDist, seedFor(w.ueSeed, ueId, 0, 9001));
end
% wrap-around: w.wrapShifts_m = [K x 2] cluster-image offsets (include [0 0]); [] = no wrap (frozen).
if isfield(w,'wrapShifts_m'), wrapShifts = w.wrapShifts_m; else, wrapShifts = []; end
for c = 1:nC
    if isempty(wrapShifts)
        d2 = max(hypot(pos(:,1)-C(c,1), pos(:,2)-C(c,2)), 10.0);  % >=10 m (UMi LOS model floor)
    else
        d2 = max(wrapDist(pos(:,1), pos(:,2), C(c,1), C(c,2), wrapShifts), 10.0);
    end
    PL = umi_los_pathloss(d2, cfg.nr.frequency_GHz, w.nrHeight_m, ueH, hE);
    if useSF
        shInd = correlated_shadow_fading(cfg, d2, cfg.channel.shadowFadingStd_dB, ...
            cfg.channel.shadowFadingCorrelationDistance_m, trajDist, ...
            seedFor(w.ueSeed, ueId, c, 1001));
        if rhoSite > 0
            sh = sqrt(rhoSite)*shCommon + sqrt(1-rhoSite)*shInd;  % corr(sh_c, sh_k) = rhoSite
        else
            sh = shInd;                                           % frozen: per-cell independent
        end
    else
        sh = zeros(N,1);
    end
    base = cfg.nr.txPower_dBm - PL + sh;
    if useAnt
        bore0 = w2_cell_boresight(C, c);                     % radial anchor (outward from centroid)
        bores = bore0 + (0:nSec-1) * (360 / nSec);           % S sectors 360/S apart (S=1 -> radial only)
        gBest = -inf(N,1);
        for sct = 1:numel(bores)
            g = link_antenna_gain(C(c,:), w.nrHeight_m, bores(sct), pos, ueH, cfg.nr.antenna);
            gBest = max(gBest, g);                           % UE served by the best sector of this site
        end
        nrRSRP(:,c) = base + gBest;
    else
        nrRSRP(:,c) = base;
    end
end

% --- LTE overlay ---------------------------------------------------------
dL = max(hypot(pos(:,1)-w.lteOverlayPos_m(1), pos(:,2)-w.lteOverlayPos_m(2)), 10.0);
PLl = umi_los_pathloss(dL, cfg.lte.frequency_GHz, w.lteHeight_m, ueH, hE);
if useSF
    shl = correlated_shadow_fading(cfg, dL, cfg.channel.shadowFadingStd_dB, ...
        cfg.channel.shadowFadingCorrelationDistance_m, trajDist, ...
        seedFor(w.ueSeed, ueId, 0, 2001));
else
    shl = zeros(N,1);
end
lteRSRP = cfg.lte.txPower_dBm - PLl + shl;
if useAnt
    boreL = atan2d(mean(pos(:,2))-w.lteOverlayPos_m(2), mean(pos(:,1))-w.lteOverlayPos_m(1));
    lteRSRP = lteRSRP + link_antenna_gain(w.lteOverlayPos_m, w.lteHeight_m, boreL, pos, ueH, cfg.lte.antenna);
end

ue = struct('time_s', t, 'position_m', pos, 'nrRSRP_dBm', nrRSRP, ...
    'lteRSRP_dBm', lteRSRP, 'ueId', ueId);
end

function s = seedFor(base, ueId, cellIdx, salt)
s = mod(base + 1009*ueId + 97*cellIdx + salt, 2^31-1);
end
function az = w2_cell_boresight(C, c)
% Each NR cell's reference boresight points radially outward from the cluster
% centroid (standard hex sectorisation heuristic). Center cell -> +x. With
% sectorsPerCell > 1 this is the anchor for the S-sector fan.
cen = mean(C,1);
d = C(c,:) - cen;
if hypot(d(1),d(2)) < 1, az = 0; else, az = atan2d(d(2), d(1)); end
end

function d2 = wrapDist(px, py, cx, cy, shifts)
% Minimum distance from each UE position to the cell, over the cluster and its
% wrap-around images. shifts = [K x 2] cluster-translation vectors; include [0 0].
d2 = inf(numel(px),1);
for k = 1:size(shifts,1)
    d2 = min(d2, hypot(px-(cx+shifts(k,1)), py-(cy+shifts(k,2))));
end
end
