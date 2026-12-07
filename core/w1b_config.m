function cfg = w1b_config(cfg)
% W1B_CONFIG  Inject the W1b completion/return/interruption/RLF parameters.
% -------------------------------------------------------------------------
% Non-destructive: adds a cfg.w1b block and flips cfg.mobility.completionModelled
% to true ONLY for W1b scoring. It never changes any existing field, so the
% paper's decision-level pipeline is untouched when this is not called.
%
% Every parameter carries a tag and a standards reference:
%   [S] standardised concept   [C] our controlled choice   [A] abstraction
%
% Call once after load_frozen_setup / environment_config:
%   cfg = w1b_config(cfg);
% -------------------------------------------------------------------------
if ~isfield(cfg,'w1b'), cfg.w1b = struct(); end

% --- handover execution / interruption -----------------------------------
% Mobility Interruption Time: data gap during inter-RAT HO execution.
% TS 38.133 inter-RAT interruption budget; value is an [A] system-level
% constant, swept in analyze_w1b to show the result is not knob-dependent.
cfg.w1b.interruptionTime_s   = def(cfg.w1b,'interruptionTime_s',   0.050);  % [A] 50 ms
cfg.w1b.interruptionSweep_s  = def(cfg.w1b,'interruptionSweep_s', [0.030 0.050 0.080]); % [A]

% --- handover EXECUTION mode: break-before-make vs make-before-make -------
% 'bbm' (default, FROZEN): legacy break-before-make. The Mobility Interruption
%   Time is a hard data gap (served SE = 0 during the HO) -- the 5G NSA/SA CHO
%   baseline, and every frozen v3.0.0 run.
% 'mbb': make-before-make (DAPS Rel-16 / LTM Rel-18, the 5G-Advanced & 6G
%   target). The source link is RETAINED through the handover command window,
%   so the MIT carries data (served SE continues) and ~0 ms interruption is
%   experienced; only a genuine RLF reestablishment / idle redirect remains a
%   true gap. [S] 3GPP TR 38.300 DAPS, TS 38.331 LTM.
% CRITICAL: executionMode changes ONLY the data-plane throughput/interruption
% reconstruction. It does NOT touch any decision time, handover time, ping-pong
% count, RLF count, or camped serving-outage -- those are byte-identical in both
% modes by construction, because the forecast-authorised premature downgrade is
% a DECISION property that is settled before this engine runs. Swept in
% run_mbb_invariance to demonstrate exactly that invariance.
cfg.w1b.executionMode = def(cfg.w1b,'executionMode','bbm');   % [A] 'bbm' (frozen) | 'mbb'

% --- return handover / ping-pong -----------------------------------------
% Reverse B2 reuses the FROZEN calibrated thresholds (b2_entry_condition),
% just with serving/neighbour swapped. Ping-pong = a handover back to the
% RAT just left within the guard time (minimum time of stay, TS 36.300).
cfg.w1b.pingpongGuard_s      = def(cfg.w1b,'pingpongGuard_s',      1.000);  % [A] MTS 1 s
cfg.w1b.pingpongGuardSweep_s = def(cfg.w1b,'pingpongGuardSweep_s',[0.5 1.0 2.0 5.0]); % [A]
cfg.w1b.maxHandovers         = def(cfg.w1b,'maxHandovers',         6);      % [C] bound the sequence
cfg.w1b.returnPolicy         = def(cfg.w1b,'returnPolicy', 'reactive_b2'); % [C] returns are standard mobility
% E6 [A]: extra return-path delay added to the RETURN (non-first) handover's
% completion and interruption, modelling an RRC release-with-redirect /
% idle-reselection return instead of a prepared handover. 0 = handover (FROZEN,
% byte-identical to every existing w1b run); swept in run_premature_return_cost.
cfg.w1b.returnExtraDelay_s   = def(cfg.w1b,'returnExtraDelay_s', 0.0);
cfg.w1b.returnExtraDelaySweep_s = def(cfg.w1b,'returnExtraDelaySweep_s', [0.0 0.10 0.50 1.00]); % [A]

% --- RLF proxy (overlay statistic, not a reestablishment FSM) -------------
% Out-of-sync when serving SINR < Qout; RLF declared when an out-of-sync
% spell lasts >= T310 after N310 lead samples (TS 38.331 5.3.10). Recovery
% topology is NOT modelled (disclosed limitation); an RLF only adds a
% reestablishment delay to the interruption budget.
cfg.w1b.rlf.Qout_dB          = def2(cfg,'defense','d2','outageSinr_dB',-8.0); % reuse frozen Qout
cfg.w1b.rlf.N310             = def(cfg.w1b,'N310', 1);        % [S] out-of-sync count to start T310
cfg.w1b.rlf.T310_s           = def(cfg.w1b,'T310_s', 1.000);  % [S] TS 38.331 default 1 s
cfg.w1b.rlf.T310Sweep_s      = def(cfg.w1b,'T310Sweep_s',[0.2 0.5 1.0]); % [A]
cfg.w1b.rlf.reestabDelay_s   = def(cfg.w1b,'reestabDelay_s', 0.200); % [A] added to interruption on RLF

% --- throughput proxy (shared with W1a; same constants) -------------------
cfg.w1b.seCeiling_bpsHz      = def(cfg.w1b,'seCeiling_bpsHz', 7.4063); % [A] NR 256-QAM
cfg.w1b.seFloorSinr_dB       = def(cfg.w1b,'seFloorSinr_dB', -10.0);   % [A] below = SE 0

% --- enable completion for W1b scoring only -------------------------------
cfg.mobility.completionModelled = true;  % [A] W1b overlay ON (paper pipeline leaves this false)
end

function v = def(s, f, d)
if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
function v = def2(cfg, a, b, c, d)
if isfield(cfg,a) && isfield(cfg.(a),b) && isfield(cfg.(a).(b),c), v = cfg.(a).(b).(c); else, v = d; end
end
