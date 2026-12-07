function cfg = w2_config(cfg)
% W2_CONFIG  Multi-cell / multi-UE topology, load, and attacker parameters.
% -------------------------------------------------------------------------
% Non-destructive: first applies w1b_config (so the completion / ping-pong /
% RLF parameters exist), then adds a cfg.w2 block. Never changes an existing
% field. Every parameter is tagged and, where a single value would look
% chosen, declared as swept.
%
%   cfg = w2_config(cfg);          % after load_frozen_setup / environment_config
% -------------------------------------------------------------------------
if exist('w1b_config','file')==2, cfg = w1b_config(cfg); end
if ~isfield(cfg,'w2'), cfg.w2 = struct(); end
w = cfg.w2;

% --- NR cluster geometry (hex grid) --------------------------------------
w.isd_m      = def(w,'isd_m', 200);        % [A] inter-site distance, dense UMi
w.nRings     = def(w,'nRings', 2);         % [C] 2 rings -> 19 cells (1+6+12)
w.nrHeight_m = def(w,'nrHeight_m', cfg.nr.bsHeight_m);
[w.nrCellPos_m, w.nrCellRing] = hexgrid(w.isd_m, w.nRings);
w.numNRcells = size(w.nrCellPos_m,1);

% --- LTE overlay (co-sited macro at cluster centroid) --------------------
w.lteOverlayPos_m = def(w,'lteOverlayPos_m', [0 0]);   % [C] macro over the cluster
w.lteHeight_m     = def(w,'lteHeight_m', cfg.lte.bsHeight_m);

% --- UE population --------------------------------------------------------
w.numUE   = def(w,'numUE', 60);            % [C] UEs dropped in the cluster
w.ueDropRadius_m = def(w,'ueDropRadius_m', w.isd_m*(w.nRings+0.5));  % drop disc
w.ueSeed  = def(w,'ueSeed', 7301);         % [C] reproducible UE drop/mobility

% --- PRB / load model (mean-field activity coupling) ---------------------
% A cell's contribution to neighbour interference scales with its load
% (served UEs / capacity), capped at 1. activityFloor keeps a minimum
% always-on reference-signal load. This is a disclosed mean-field model.
w.prbPerCell       = def(w,'prbPerCell', cfg.nr.numPRB);  % reuse NR PRBs
w.loadActivityFloor= def(w,'loadActivityFloor', 0.1);     % [A] min activity
w.loadModel        = def(w,'loadModel', 'meanfield_activity');
w.loadIters        = def(w,'loadIters', 4);               % [A] association fixed-point sweeps

% --- attacker targeting ---------------------------------------------------
% The external-RF attacker raises interference at the victim UE's serving
% NR cell(s), exactly as in the single-cell study; W2 adds which/how many
% UEs are targeted. Powers reuse the frozen sweep.
w.attackFracUE   = def(w,'attackFracUE', 1.0);   % [C] fraction of UEs targeted (sweepable)
w.attackPowers_dBm = def(w,'attackPowers_dBm', cfg.predictiveMobility.selection.powers_dBm);
% received directional-attack interference at the victim's serving cell (dBm);
% the sweep variable for W2 (maps to attacker EIRP at a stated range). [A]
w.attackInterf_dBm = def(w,'attackInterf_dBm', [-70 -60 -50 -45]);
w.attackWindow_s   = def(w,'attackWindow_s', [40 80]);   % [C] 40 s attack window

% --- NR-primary mobility thresholds (W2 scenario) ------------------------
% Intra-NR A3: neighbour must exceed serving by this offset to hand over.
% NR->LTE is a DEEP-coverage fallback only (not co-primary): the single-cell
% B2 entry (NR SINR < 10 dB) is far too eager in the interference-limited
% cluster, so W2 uses a low threshold -> UEs stay on NR and hand between NR
% cells, which is where the attack forces ping-pong. [A] disclosed choice.
w.a3Offset_dB      = def(w,'a3Offset_dB', 3.0);         % [S] A3 offset (TS 38.331)
w.b2ToLTE_SINR_dB  = def(w,'b2ToLTE_SINR_dB', 0.0);     % [A] LTE fallback below this NR SINR
w.a3OffsetSweep_dB = def(w,'a3OffsetSweep_dB', [2 3 4]); % [A]
w.maxHandovers     = def(w,'maxHandovers', 60);         % [C] high cap: 120 s of roaming

% --- ping-pong guard reuse (from w1b) ------------------------------------
if isfield(cfg,'w1b')
    w.pingpongGuard_s      = def(w,'pingpongGuard_s', cfg.w1b.pingpongGuard_s);
    w.pingpongGuardSweep_s = def(w,'pingpongGuardSweep_s', cfg.w1b.pingpongGuardSweep_s);
end

cfg.w2 = w;
end

% ------------------------------------------------------------------------
function [pos, ring] = hexgrid(d, nRings)
% hex lattice of cell centres, ISD = d, up to nRings around the origin.
pos = [0 0]; ring = 0;
for q = -nRings:nRings
    for r = -nRings:nRings
        s = -q-r;
        hd = max([abs(q) abs(r) abs(s)]);     % hex distance from centre
        if hd>=1 && hd<=nRings
            x = d*(q + r/2); y = d*(sqrt(3)/2 * r);
            pos(end+1,:) = [x y]; ring(end+1,1) = hd; %#ok<AGROW>
        end
    end
end
end

function v = def(s,f,d)
if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
