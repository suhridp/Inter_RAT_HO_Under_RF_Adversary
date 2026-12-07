function cfg = environment_config()
% ENVIRONMENT_CONFIG  (canonical_project_v2)
% -------------------------------------------------------------------------
% Master configuration for the standards-anchored NR -> E-UTRA predictive
% mobility security study. Every later step reads ONLY this structure;
% no driver may hard-code a value that is defined here.
%
% Research question:
%   Can an external, credential-less RF emitter perturb an RS-SINR-triggered
%   NR -> E-UTRA mobility decision, and does a predictive (forecast-based)
%   decision path respond differently from the reactive (measured) path?
%
% TAGS
%   [S] standardized (3GPP-defined semantics or values)
%   [D] 3GPP-derived model (e.g. TR 38.901 path loss)
%   [C] configuration choice of this study
%   [A] research abstraction (must be listed as a limitation)
%
% This is a standards-anchored SYSTEM-LEVEL model, not a compliant
% UE / gNB / eNB implementation.
%
% References
%   TS 38.215 (NR measurements), TS 38.331 (NR RRC, Event B2, L3 filter),
%   TS 36.214 / 36.331 (E-UTRA), TR 38.901 (BS-UE channel),
%   TR 37.885 (device-to-device / V2V channel, used for the attacker link)
%
% CHANGE LOG (v2 vs canonical_project v1)
%   - cfg.version + cfg.seeds: disjoint dataset / calibration / evaluation
%     seed namespaces (audit D-9).
%   - Clean interference floor with load variation, so RS-SINR is no longer
%     an affine copy of RSRP (audit D-10).
%   - Measurement period 40 ms; L3 filter alpha adapted to keep the
%     200 ms time constant of k = 4 (audit D-16).
%   - Forecast horizon 10 x 40 ms = 400 ms >= TTT (audit D-11).
%   - B2 trigger quantity = RS-SINR (user decision, audit D-3).
%   - Non-zero network-decision and target-access delays (audit D-14).
%   - Attacker coupling is frequency-aware; a 3.5 GHz emitter does not
%     couple into a 1.8 GHz receiver (audit D-5).
% -------------------------------------------------------------------------

%% 1. VERSION AND REPRODUCIBILITY ========================================
cfg.version = 'v3.0.0';   % 2.1 coverage-edge B2; 2.2 vehicular speeds, margin-based start (attacker fields do not change data)                              % [C]
cfg.createdFrom = 'canonical_project_pre_smoke audit 2026-10-07';

% Seed namespaces. A realization seed is base + realizationId, with
% realizationId in 1..namespaceWidth. Bases are spaced so the ranges can
% never overlap; validate_seed_namespaces() asserts this.
cfg.seeds.namespaceWidth   = 100000;                 % [C]
cfg.seeds.datasetBase      = 1000000;                % [C] predictor data
cfg.seeds.calibrationBase  = 2000000;                % [C] B2 thresholds
cfg.seeds.evaluationBase   = 3000000;                % [C] security runs
cfg.seeds.splitSeed        = 2026;                   % [C] group split
cfg.seeds.trainingInitSeed = 170217;                 % [C] network init
cfg.seeds.trainingShuffleSeed = 172217;              % [C] minibatch order
cfg.seeds.attackTimingSeed = 4026;                   % [C]
% Independent random streams inside one realization. Stream s of
% realization r uses  base + s*namespaceWidth + r  (realization_seed.m),
% so no two (namespace, stream, realization) triples share a seed.
cfg.seeds.streamOffset.trajectory   = 0;             % [C] stream index
cfg.seeds.streamOffset.nrShadow     = 1;             % [C]
cfg.seeds.streamOffset.lteShadow    = 2;             % [C]
cfg.seeds.streamOffset.nrLoad       = 3;             % [C]
cfg.seeds.streamOffset.lteLoad      = 4;             % [C]
cfg.seeds.streamOffset.attackShadow = 5;             % [C]
cfg.seeds.streamOffset.benign       = 6;             % [C] benign-event robustness (stage 7)
cfg.seeds.streamOffset.measNoise    = 7;             % [C] measurement-error sensitivity
cfg.seeds.streamOffset.realism      = 8;             % [C] stage-11 site orientation and NLOS segments

% Legacy field kept ONLY so unconverted v1 helpers still run. v2 code must
% use cfg.seeds.* via realization_seed(). Remove at audit row 27.
cfg.rngSeed = cfg.seeds.evaluationBase;              % [C] legacy

cfg.numGroups.dataset     = 500;                     % [C]
cfg.numGroups.calibration = 500;                     % [C]
cfg.numGroups.evaluation  = 500;                     % [C]
cfg.numEnvironmentSeeds   = cfg.numGroups.dataset;   % [C] legacy alias

%% 2. TIME GRID AND MEASUREMENT PERIOD ===================================
% One simulation sample = one L1 measurement sample delivered to L3.
% 40 ms is a representative NR intra/inter-RAT measurement rate (it is not
% a single standardized value; TS 38.133 period requirements depend on
% DRX, SSB/SMTC periodicity and carrier count).                    [C]/[A]
cfg.simTime.dt_s       = 0.040;                      % [C]
cfg.simTime.duration_s = 120.0;                      % [C]
cfg.simTime.start_s    = 0.0;                        % [C]
cfg.simTime.numSamples = round(cfg.simTime.duration_s / cfg.simTime.dt_s) + 1;
cfg.simTime.timeVector = (0:cfg.simTime.numSamples-1).' * cfg.simTime.dt_s;
cfg.measurement.period_s = cfg.simTime.dt_s;         % [C]

%% 3. SCENARIO ===========================================================
cfg.scenario.name = 'UMi_LOS_controlled';
cfg.scenario.environment = 'UMi-Street-Canyon';      % [D] TR 38.901
cfg.scenario.linkState = 'LOS';                      % [C]
cfg.scenario.min2DDistance_m = 10.0;                 % [D] UMi validity
cfg.scenario.max2DDistance_m = 5000.0;               % [D] UMi validity
cfg.scenario.effectiveEnvironmentHeight_m = 1.0;     % [D] UMi hE

%% 4. UE AND MOBILITY ====================================================
cfg.ue.height_m = 1.5;                               % [D]
% Vehicular population (decision 2026-10-07): 36-81 km/h. Pedestrian
% speeds cannot traverse the ~5 dB-fluctuating coverage edge in 120 s.
cfg.ue.speedSweep_mps = [10 12.5 15 17.5 20 22.5];   % [C] assigned by id
cfg.ue.directionRange_deg = [-10 10];                % [C]
cfg.ue.lateralOffsetRange_m = [20 80];               % [C]
% Every UE starts well inside NR coverage: at the x where the MEAN NR
% RS-SINR (mean propagation model; nominal_b2_crossing_x.m) equals the
% serving entry level + startSinrMargin_dB, plus a small uniform jitter.
% 15 dB is about 3 standard deviations of shadowing + load fluctuation,
% so B2 is not met at the start by chance. Uses geometry only, never a
% realized outcome.                                                    [C]
cfg.ue.startSinrMargin_dB = 15.0;                   % [C]
cfg.ue.startJitter_m = [-25 25];                    % [C]
cfg.ue.startPlacement = 'mean_sinr_margin_inside_coverage';
cfg.ue.useSpatialEnvironment = true;                 % [C]
cfg.ue.speed_mps = 5.0;                              % [C] legacy default
cfg.ue.initialPosition_m = [0.0, 0.0];               % [C] legacy default
cfg.ue.direction_deg = 0.0;                          % [C] legacy default

%% 5. CELLS ==============================================================
cfg.nr.name = 'NR_1';
cfg.nr.frequency_GHz = 3.5;                          % [C] n78
cfg.nr.bandwidth_MHz = 20;                           % [C]
cfg.nr.subcarrierSpacing_kHz = 15;                   % [C]
cfg.nr.numPRB = 106;                                 % [S] TS 38.101-1, 20 MHz @ 15 kHz
cfg.nr.txPower_dBm = 43.0;                           % [C]
cfg.nr.bsHeight_m = 10.0;                            % [D] UMi
cfg.nr.cellPosition_m = [0.0, 0.0];                  % [C]
cfg.nr.referenceSignal.name = 'NR_SS_RS';
cfg.nr.referenceSignal.reType = 'SSB';
cfg.nr.referenceSignal.numREPerPRB = 12;             % [A] uniform RE power
cfg.nr.referenceSignal.powerAllocation_dB = 0.0;     % [C]

cfg.lte.name = 'LTE_1';
cfg.lte.frequency_GHz = 1.8;                         % [C] band 3
cfg.lte.bandwidth_MHz = 10;                          % [C]
cfg.lte.numRB = 50;                                  % [S] TS 36.101, 10 MHz
cfg.lte.txPower_dBm = 43.0;                          % [C]
cfg.lte.bsHeight_m = 10.0;                           % [D] UMi
cfg.lte.cellPosition_m = [500.0, 0.0];               % [C]
cfg.lte.referenceSignal.name = 'LTE_CRS';
cfg.lte.referenceSignal.numREPerPRB = 12;            % [A] uniform RE power
cfg.lte.referenceSignal.powerAllocation_dB = 0.0;    % [C]

cfg.geometry.nrCellPosition_m  = cfg.nr.cellPosition_m;
cfg.geometry.lteCellPosition_m = cfg.lte.cellPosition_m;
cfg.geometry.ueHeight_m        = cfg.ue.height_m;

%% 6. CHANNEL (BS <-> UE) ================================================
cfg.channel.model = 'TR_38.901_UMi_LOS';             % [D]
cfg.channel.useBreakpointModel = true;               % [D]
cfg.channel.effectiveEnvironmentHeight_m = cfg.scenario.effectiveEnvironmentHeight_m;
cfg.channel.shadowFadingStd_dB = 4.0;                % [D] UMi LOS
cfg.channel.shadowFadingCorrelationDistance_m = 10.0; % [D] UMi LOS
cfg.channel.useCorrelatedShadowFading = true;        % [D]
cfg.channel.useSmallScaleFading = false;             % [A] Tier 1 limitation
cfg.channel.smallScaleFadingModel = 'none';
cfg.channel.smallScaleFadingStd_dB = 0.0;

%% 7. NOISE ==============================================================
cfg.noise.thermalNoiseDensity_dBmHz = -174.0;        % [D] kT at 290 K
cfg.noise.noiseFigure_dB = 7.0;                      % [C] UE NF
% Noise is integrated over the OCCUPIED bandwidth (audit row 3).
cfg.noise.nrBandwidth_Hz  = cfg.nr.numPRB  * 12 * cfg.nr.subcarrierSpacing_kHz * 1e3; % 19.08 MHz
cfg.noise.lteBandwidth_Hz = cfg.lte.numRB * 12 * 15e3;                                 % 9.00 MHz
cfg.noise.bandwidthDefinition = 'occupied_PRB_bandwidth';

%% 8. CLEAN (NON-ADVERSARIAL) INTERFERENCE ================================
% Interference-over-thermal floor with slow load variation, independent
% per RAT and independent of the serving-link geometry. Without it,
% RS-SINR = RSRP + constant and carries no information of its own
% (audit D-10).                                                       [A]
%
%   I(t) [dBm] = N [dBm] + IoT_mean + x(t),
%   x(t) = Gauss-Markov, std loadStd_dB, correlation time loadTau_s
cfg.interference.enabled = true;                     % [C]
cfg.interference.model = 'iot_floor_with_load_variation';
cfg.interference.nrIoTMean_dB  = 6.0;                % [A] moderately loaded UMi
cfg.interference.lteIoTMean_dB = 6.0;                % [A]
cfg.interference.loadStd_dB    = 3.0;                % [A]
cfg.interference.loadTau_s     = 2.0;                % [A]
cfg.interference.source = 'clean_background_load';
% Legacy fields read by unconverted v1 build_radio_environment.
cfg.interference.otherCellFloor_dBm = -Inf;
cfg.interference.otherCellFloorAppliesTo = {'NR','LTE'};
cfg.interference.nrExternalPower_dBm = -Inf;
cfg.interference.lteExternalPower_dBm = -Inf;

%% 8b. TRANSMITTER IMPAIRMENTS ========================================
% Maximum BS EVM for 256QAM is 3.5 % in TS 38.104 (NR) and TS 36.104
% (E-UTRA). Treating EVM as signal-proportional noise caps SINR at
% -20log10(0.035) = 29.1 dB, which keeps RS-SINR inside the TS 38.133
% SS-SINR reporting range (-23..40 dB) and matches the saturation seen in
% deployed networks.                                                  [D]
cfg.impairments.evm.enabled = true;
cfg.impairments.evm.nr  = 0.035;                    % [D] TS 38.104, 256QAM
cfg.impairments.evm.lte = 0.035;                    % [D] TS 36.104, 256QAM

%% 9. MEASUREMENTS =======================================================
cfg.measurement.domain = 'reference_signal_RE_power';            % [A]
cfg.measurement.rsrp.enabled = true;
cfg.measurement.rsrp.measurementDomain = 'reference_signal_resource_elements';
cfg.measurement.rsrp.useTotalCarrierPowerShortcut = false;
cfg.measurement.rsSinr.enabled = true;
cfg.measurement.rsSinr.formula = 'P_RS/(P_I_RS + P_N_RS)';       % [S] TS 38.215 SS-SINR concept
cfg.measurement.rsSinr.useConsistentREDomain = true;
cfg.measurement.referenceSignal.interferenceDomain = 'same_reference_signal_RE_domain';
cfg.measurement.referenceSignal.averageAcrossREs = true;

%% 10. L3 FILTER (TS 38.331 5.5.3.2) =====================================
% Fn = (1 - a) Fn-1 + a Mn,  a = 1/2^(k/4)  is specified for a 200 ms
% input period; for other periods the UE must preserve the filter's time
% characteristics. Equal decay per unit time gives
%   a_eff = 1 - (1 - a)^(T / 200 ms).
cfg.filter.enabled = true;                           % [S]
cfg.filter.type = 'exponential_L3';                  % [S]
cfg.filter.k = 4;                                    % [S] filterCoefficient fc4
cfg.filter.referencePeriod_s = 0.200;                % [S]
cfg.filter.alphaReference = 1 / (2^(cfg.filter.k/4));                 % 0.5
cfg.filter.inputInterval_s = cfg.measurement.period_s;
cfg.filter.alpha = 1 - (1 - cfg.filter.alphaReference)^ ...
    (cfg.filter.inputInterval_s / cfg.filter.referencePeriod_s);      % 0.1294
cfg.filter.alphaRule = 'time_constant_preserving';
cfg.measurement.l3Filter = cfg.filter;

%% 11. EVENT B2 AND MOBILITY ============================================
% Event B2 (TS 38.331 5.5.4.9), NR serving -> E-UTRA neighbour:
%   entering: Mp + Hys < Thresh1  AND  Mn + Ofn + Ocn - Hys > Thresh2
% triggerQuantity SINR is a valid choice for both thresholds
% (MeasTriggerQuantity / MeasTriggerQuantityEUTRA include sinr).      [S]
cfg.mobility.measurementEvent = 'B2';                % [S]
cfg.mobility.targetRAT = 'EUTRA';                    % [S]
cfg.mobility.b2.triggerQuantity = 'SINR';            % [S] value, [C] choice
cfg.mobility.b2.hysteresis_dB = 2.0;                 % [S] range 0..15 dB, 0.5 dB steps
cfg.mobility.b2.offsetFrequency_dB = 0.0;            % [S]
cfg.mobility.b2.offsetCell_dB = 0.0;                 % [S]
% Coverage-edge B2 (decision 2026-10-07): leave NR when its RS-SINR falls
% below an edge level while E-UTRA is above a usable level. The ENTRY
% LEVELS are research configuration, swept in a sensitivity analysis.
% Signalled thresholds absorb the hysteresis:
%   Thresh1 = entryServing + Hys     ->  entering B2-1 <=> Mp < entryServing
%   Thresh2 = entryNeighbour - Hys   ->  entering B2-2 <=> Mn > entryNeighbour
% Both are on the RRC 0.5 dB grid within -23..40 dB.                 [S]/[C]
cfg.mobility.b2.thresholdMode = 'fixed_coverage_edge';
cfg.mobility.b2.entryLevelServing_dB   = 10.0;       % [C] NR edge
cfg.mobility.b2.entryLevelNeighbour_dB = 10.0;       % [C] usable E-UTRA
cfg.mobility.b2.sensitivityEntryLevels_dB = [5 10 15]; % [C] sweep (both levels)
cfg.mobility.b2.sinrThreshold1_dB = ...
    cfg.mobility.b2.entryLevelServing_dB + cfg.mobility.b2.hysteresis_dB;    % 12.0
cfg.mobility.b2.sinrThreshold2_dB = ...
    cfg.mobility.b2.entryLevelNeighbour_dB - cfg.mobility.b2.hysteresis_dB;  % 8.0
cfg.mobility.b2.threshold1_dBm = NaN;                % [C] RSRP variant (unused)
cfg.mobility.b2.threshold2_dBm = NaN;                % [C] RSRP variant (unused)
cfg.mobility.b2.thresholdsSource = 'fixed_coverage_edge (environment_config)';
cfg.mobility.ttt_s = 0.320;                          % [S] timeToTrigger ms320
cfg.mobility.ttt.useTimestampComparison = true;
cfg.mobility.networkDecisionDelay_s = 0.040;         % [A] report -> command
cfg.mobility.targetAccessDelay_s    = 0.040;         % [A] command -> access
cfg.mobility.executionModel = 'explicit_protocol_stage_state_machine';
cfg.mobility.events = {'B2_ENTRY','TTT_RUNNING','MEASUREMENT_REPORT', ...
    'NETWORK_DECISION','MOBILITY_FROM_NR_COMMAND','TARGET_ACCESS'};
cfg.mobility.completionModelled = false;             % [A] no RLF / failure model
cfg.groundTruth.enabled = true;
cfg.groundTruth.policy = 'reactive_B2_timestamp_TTT_reference';
cfg.groundTruth.attackFreeReference = true;

%% 12. PREDICTION =======================================================
cfg.prediction.enabled = true;
cfg.prediction.inputChannels = {'NR_RSRP','LTE_RSRP','NR_RS_SINR','LTE_RS_SINR'};
cfg.prediction.channels = cfg.prediction.inputChannels;          % legacy alias
cfg.prediction.targetChannels = {'NR_RS_SINR','LTE_RS_SINR'};    % what B2 consumes
cfg.prediction.target = 'future_RS_SINR';
cfg.prediction.historyLength_samples = 10;           % [C] 400 ms
cfg.prediction.horizon_samples = 10;                 % [C] 400 ms
cfg.prediction.horizon_s = cfg.prediction.horizon_samples * cfg.simTime.dt_s;
cfg.prediction.layout = 'channel_fastest';           % see forecast_layout.m
cfg.prediction.models = {'persistence','linear','GRU'};
cfg.prediction.primaryModel = 'GRU';
cfg.prediction.gru.hiddenUnits = 32;                 % [C]
cfg.prediction.gru.batchSize = 256;                  % [C]
cfg.prediction.gru.maxEpochs = 20;                   % [C]
cfg.prediction.gru.learnRate = 1e-3;                 % [C]
cfg.prediction.gru.gradientClip = 5;                 % [C]
cfg.prediction.split.trainGroups = 350;              % [C]
cfg.prediction.split.valGroups = 75;                 % [C]
cfg.prediction.split.testGroups = 75;                % [C]
cfg.prediction.normalization = 'training_rows_zscore';

%% 13. PREDICTIVE MOBILITY (research abstraction) ========================
cfg.predictiveMobility.enabled = true;
cfg.predictiveMobility.modes = {'reactive','predictive_no_precommitment'};
cfg.predictiveMobility.activeMode = 'predictive_no_precommitment';
% Predicted TTT: prepare at t if the B2 entry condition is forecast to
% hold on every future sample k = k0 .. k0 + TTT/dt within the horizon.
cfg.predictiveMobility.predictedTTTRule = 'all_samples_in_window';
cfg.predictiveMobility.windowStart_samples = 1;      % [C]
cfg.predictiveMobility.recheckRule = 'current_B2_entry_condition'; % [A]
% Measured confirmation before the decision request: the measured B2 entry
% condition must hold on the last m samples (m = 1: single instant, the
% v2.2 design). m = TTT/dt + 1 needs the same measured run as reactive,
% so the forecast can no longer advance the decision (no lead). The sweep
% gives the lead vs. robustness trade-off (defense D-1). Decision layer
% only: dataset, model and calibration are unchanged, so cfg.version is
% not bumped.
cfg.predictiveMobility.recheckWindow_samples = 1;              % [C]
cfg.predictiveMobility.recheckWindowSweep_samples = [1 2 3 5 9]; % [C] 9 = reactive-equivalent
% Selection rule for the defended window (run_stage5_select_recheck_window,
% CALIBRATION namespace only): the SMALLEST m in the sweep whose upper 95%
% bound of the forced-downgrade difference (GRU - reactive, percentage
% points, trajectory-cluster bootstrap) is <= the non-inferiority margin
% at EVERY attack power. Margin fixed at 5 pp before the calibration run;
% note: chosen after the v2.2 evaluation sweep had been seen (disclosed).
cfg.predictiveMobility.selection.margin_pp = 5;                % [C]
cfg.predictiveMobility.selection.powers_dBm = [-10 0 10 23];   % [C] 23 = UE power class 3
% Endpoint used by the rule. 'tolerant' (final): forced = clean B2
% condition false over the whole TTT after the decision. Adopted after the
% oracle control showed the instantaneous endpoint penalises decisions
% taken at the start of a condition episode (an oracle that can decide at
% most one TTT before reactive scored +29 pp). 'instantaneous' kept for
% reporting. Disclosed as a post-hoc endpoint change.
cfg.predictiveMobility.selection.endpoint = 'tolerant';        % [C]
cfg.predictiveMobility.maxDecisionsPerRun = 1;       % [C] first decision only
cfg.predictiveMobility.modelingStatus = ...
    'research_abstraction_not_3GPP_procedure';       % [A]

%% 13b. DEFENSE D-2: RSRP/SINR CONSISTENCY DETECTOR =====================
% An in-band interferer lowers RS-SINR but not RSRP. The detector compares
% the measured (L3) NR RS-SINR with the SINR expected for the measured
% RSRP, learned from CLEAN dataset-namespace trajectories (per-cell
% RSRP -> SINR baseline, binned median). Residual r = SINR - f(RSRP).
% Flag when r < -theta on every one of the last k samples. theta is set
% on CLEAN calibration trajectories only (no attack data) so that the
% share of trajectories with any flag before their clean reactive B2
% report equals the false-alarm budget.                              [A]
cfg.defense.d2.fitNamespace = 'dataset';                       % [C]
cfg.defense.d2.fitGroups = 200;                                % [C] dataset ids 1..200
cfg.defense.d2.rsrpBinWidth_dB = 1.0;                          % [C]
cfg.defense.d2.minBinCount = 50;                               % [C]
cfg.defense.d2.persistence_samples = round(cfg.mobility.ttt_s / cfg.simTime.dt_s) + 1; % [C] 9 = one TTT run
cfg.defense.d2.hold_s = 1.0;                                   % [C] suppression held after the last flag
cfg.defense.d2.falseAlarmBudgets = [0.01 0.05];                % [C] primary = first
% Policies when flagged:
%  'fallback' : predictive path suspended, standard reactive B2 still runs
%               (the defended UE is never worse than reactive)
%  'hold'     : all B2 decisions suspended while flagged, unless the
%               measured NR SINR is below an outage level for a full TTT
%               with LTE usable (emergency handover)
cfg.defense.d2.policies = {'fallback','hold'};                 % [C]
cfg.defense.d2.outageSinr_dB = -8.0;   % [A] proxy for Qout (10% PDCCH BLER), not a 3GPP number

%% 13c. STAGE 7: BENIGN-EVENT ROBUSTNESS OF THE DETECTORS ==============
% Legitimate events that also lower SINR, used to test whether a detector
% separates the jammer from ordinary radio dynamics. All detectors stay
% frozen (thresholds from clean calibration data only); nothing below is
% used for calibration. Events sit inside the geometry-relative window
% (nominal edge crossing - 25 s, 30 s), where handover decisions happen.
cfg.benign.nlos.offsetInWindow_s = 10;        % [C]
cfg.benign.nlos.duration_s = 10;              % [C] UE behind a building for 10 s
%   NR serving link switches to TR 38.901 UMi NLOS path loss          [D]
%   (PL_NLOS = max(PL_LOS, 35.3 log10 d3D + 22.4 + 21.3 log10 fc - 0.3(hUT - 1.5)))
cfg.benign.neighbour.txPower_dBm = 24;        % [S] TS 38.104 local-area BS maximum
cfg.benign.neighbour.height_m = 10;           % [D] UMi model domain
cfg.benign.neighbour.lateral_m = 400;         % [C] small cell 400 m off the street axis, at x_B2
%   co-channel NR small cell switches on for the whole window;
%   TR 38.901 UMi LOS path loss, 0 dBi; adds to NR interference only      [A]
cfg.benign.load.delta_dB = 6;                 % [C] inter-cell load surge (+6 dB IoT)
cfg.benign.load.offsetInWindow_s = 10;        % [C]
cfg.benign.load.duration_s = 5;               % [C]
cfg.benign.measNoise.sigma_dB = [1 2];        % [C] i.i.d. estimation error on raw RSRP and SINR
cfg.benign.measNoise.rsrpStep_dB = 1;         % [S] TS 38.133 RSRP reporting resolution
cfg.benign.measNoise.sinrStep_dB = 0.5;       % [S] TS 38.133 SS-SINR reporting resolution
% Baseline detectors (same calibration rule and budgets as D-2)
cfg.defense.baselines.sinrDrop.window_samples = 25;   % [C] 1 s SINR-drop window
cfg.defense.baselines.cusum.kappa_dB = 3;             % [C] ~2x the clean within-bin MAD (1.43 dB)

%% 13d. STAGE 9: MEASUREMENT-MODEL SENSITIVITY ==========================
% The decision grid (40 ms), TTT, GRU and detectors are FROZEN. What changes
% is how the UE obtains the L3-filtered values on that grid
% (measurement_model.m):
%   period_s : L1 measurement period. The L3 filter runs once per L1 sample
%              with the time-constant-preserving a_eff (TS 38.331 5.5.3.2);
%              the latest filtered value is held on the 40 ms grid. 20 ms
%              samples are linearly interpolated from the 40 ms channel.  [A]
%   sigma_dB : i.i.d. Gaussian estimation error per L1 sample on NR/LTE
%              RSRP and RS-SINR (cf. TS 38.133 accuracy requirements).    [A]
%   quantize : L3 output rounded to the TS 38.133 reporting resolution
%              (RSRP 1 dB, SS-SINR 0.5 dB); conservative: every decision
%              stage sees the reported values.                           [S]/[A]
% Reference row = the frozen v2 measurement model (must reproduce v2).
% Design: error sweep at 40 ms; cadence at sigma 0 and 2 dB; quantization
% at sigma 0 and 2 dB.                                                    [C]
mmRows = { ...  name          period  sigma quant
    'ref',          0.040, 0, false; ...
    'err1',         0.040, 1, false; ...
    'err2',         0.040, 2, false; ...
    'err3',         0.040, 3, false; ...
    'cad20',        0.020, 0, false; ...
    'cad20_err2',   0.020, 2, false; ...
    'cad80',        0.080, 0, false; ...
    'cad80_err2',   0.080, 2, false; ...
    'quant',        0.040, 0, true; ...
    'quant_err2',   0.040, 2, true};
cfg.stage9.conditions = cell2struct(mmRows, {'name','period_s','sigma_dB','quantize'}, 2);
cfg.stage9.attackPowers_dBm = [-10 0 10 23];          % [C] at x_B2 (offset 0)
cfg.stage9.positionOffset_m = 0;                      % [C]

%% 13e. STAGE 10: OUT-OF-DISTRIBUTION MOBILITY FOR THE FROZEN GRU =======
% The GRU was trained on constant speeds in cfg.ue.speedSweep_mps
% (10-22.5 m/s). Stage 10 evaluates it, frozen, on mobility it never saw.
% Same evaluation ids (heading, lateral offset, shadowing and load draws)
% as the in-distribution reference, so the profiles are paired.
%   constant : speeds assigned by id; runs slower than 10 m/s are
%              lengthened to 120 s x 10 / v so every UE covers the same path
%   ramp     : constant v0, then a linear speed change to v1 at |accel|
%              that ENDS at the nominal edge crossing x_B2                [C]
%   stopgo   : sweep speed, brake at decel to a stop AT x_B2, stand still
%              stop_s, accelerate back at accel (traffic light at the
%              coverage edge); the run is lengthened by the time lost      [C]
% Accelerations: comfortable urban driving, 1.5-2.5 m/s^2.               [A]
% The geometry-relative attacker uses the UE's actual kinematics (first
% time the UE reaches x_B2), consistent with the stage-4 threat model.    [A]
pr = @(name, type, speeds, v0, v1, accel, decel, stop) struct('name', name, 'type', type, ...
    'speeds_mps', speeds, 'v0_mps', v0, 'v1_mps', v1, 'accel_mps2', accel, ...
    'decel_mps2', decel, 'stop_s', stop);
sw = cfg.ue.speedSweep_mps;
cfg.stage10.profiles = [ ...
    pr('in',     'constant', sw,                              NaN, NaN, NaN, NaN, NaN); ...
    pr('interp', 'constant', [11.25 13.75 16.25 18.75 21.25], NaN, NaN, NaN, NaN, NaN); ...
    pr('slow',   'constant', [5 7.5],                         NaN, NaN, NaN, NaN, NaN); ...
    pr('fast',   'constant', [25 27.5 30],                    NaN, NaN, NaN, NaN, NaN); ...
    pr('accel',  'ramp',     10,                              10,  20,  1.5, NaN, NaN); ...
    pr('decel',  'ramp',     20,                              20,  10,  1.5, NaN, NaN); ...
    pr('stopgo', 'stopgo',   sw,                              NaN, NaN, 2.0, 2.5, 10)];
cfg.stage10.referenceSpeed_mps = 10;                  % [C] slower runs are lengthened to this path length
cfg.stage10.attackPowers_dBm = [-10 0 10 23];         % [C] at x_B2, geometry-relative window
cfg.stage10.positionOffset_m = 0;                     % [C]

%% 13f. STAGE 11: PHYSICAL REALISM (EVALUATION ONLY, PIPELINE FROZEN) ===
% Applied on top of the v2 environment (apply_realism.m); dataset, GRU,
% B2 thresholds, m* and D-2 stay frozen. Each feature alone, then all.
%  antenna : TR 38.901 Table 7.3-1 sector element for NR and LTE, 3
%            sectors per site, UE served by the best sector, random site
%            orientation per trajectory; the jammer keeps 0 dBi.       [D]
%            Background interference keeps its v2 definition (IoT over
%            thermal noise), so the BS gain raises SINR where noise
%            dominates.                                                  [A]
%            The geometry-aware attacker recomputes the nominal edge with
%            the antenna gains (site orientation is observable) and moves
%            to it; window timing follows.                              [A]
%  attackerShadow : TR 37.885 V2V shadowing on the jammer link
%            (cfg.attacker.shadowFadingStd_dB, 10 m decorrelation).      [D]
%  nlos    : one NLOS stretch per link (NR and LTE independently), TR
%            38.901 UMi NLOS path loss, segmentLength_m long with linear
%            transitions, placed uniformly from 300 m before to 100 m after
%            the nominal edge along the path. Neither attacker nor
%            geometry model knows it.                                    [C]
cfg.stage11.antenna.maxGain_dBi = 8;          % [S] TR 38.901 Table 7.3-1
cfg.stage11.antenna.hpbwH_deg = 65;           % [S]
cfg.stage11.antenna.hpbwV_deg = 65;           % [S]
cfg.stage11.antenna.frontBack_dB = 30;        % [S] A_m
cfg.stage11.antenna.slaV_dB = 30;             % [S]
cfg.stage11.antenna.downtilt_deg = 10;        % [C] mechanical, UMi 10 m mast
cfg.stage11.antenna.numSectors = 3;           % [C]
cfg.stage11.nlos.segmentLength_m = 60;        % [C] one building block / intersection
cfg.stage11.nlos.transition_m = 10;           % [A] soft LOS<->NLOS change (cf. TR 38.901 7.6.3)
cfg.stage11.nlos.placeFromEdge_m = [-300 100];% [C] along the path, relative to the nominal edge
cr = {'ref', false, false, false; 'antenna', true, false, false; ...
      'attShadow', false, true, false; 'nlos', false, false, true; 'all', true, true, true};
cfg.stage11.conditions = cell2struct(cr, {'name','antenna','attackerShadow','nlos'}, 2);
cfg.stage11.attackPowers_dBm = [-10 0 10 23];  % [C]


cfg.attacker.enabled = false;
cfg.attacker.model = 'external_credentialless_RF';   % [A]
cfg.attacker.compromiseKeys = false;
cfg.attacker.compromiseUE = false;
cfg.attacker.compromiseRAN = false;
cfg.attacker.directFeatureModification = false;
cfg.attacker.attackPath = 'RF_transmission_to_channel_to_measurement';
cfg.attacker.txPower_dBm = -10.0;                    % [C] swept in row 23
cfg.attacker.txPowerSweep_dBm = [-30 -20 -10 0 10];  % [C]
cfg.attacker.frequency_GHz = cfg.nr.frequency_GHz;   % [C] in-band to NR
cfg.attacker.bandwidth_MHz = cfg.nr.bandwidth_MHz;   % [A] wideband, flat
cfg.attacker.height_m = 1.5;                         % [C]
cfg.attacker.antennaGain_dBi = 0.0;                  % [A] isotropic Tier 1
cfg.attacker.pathLossModel = 'TR_37.885_V2V_urban_LOS'; % [D] row 5
cfg.attacker.minModelDistance_m = 1.0;               % [C] below: out-of-domain flag
% Coupled power = received power x (overlap bandwidth / attacker
% bandwidth): flat emitter PSD; zero when the bands do not overlap
% (adjacent-channel leakage ignored).                                  [A]
cfg.attacker.couplingRule = 'band_overlap_fraction';
cfg.attacker.shadowFadingEnabled = false;            % [A] Tier 1: deterministic link
cfg.attacker.shadowFadingStd_dB = 3.0;               % [D] TR 37.885 V2V LOS (if enabled)
cfg.attacker.attackTypes = {'sinr_only'};            % interference only (decision 1)
cfg.attacker.attackType = 'sinr_only';
% Timing strategies (both independent of the realized clean outcome):
%  predetermined     : same wall-clock window for every run           [C]
%  geometry_relative : window placed relative to the UE's NOMINAL edge
%                      crossing time (mean model + kinematics). Models an
%                      attacker who knows the cell-edge location and the
%                      UE's speed: a stronger, separately named threat. [A]
cfg.attacker.timingStrategies = {'predetermined','geometry_relative'};
cfg.attacker.startTime_s = 10.0;                     % [C] predetermined, covers most clean reports
cfg.attacker.duration_s = 40.0;                      % [C]
cfg.attacker.geometryOnsetOffset_s = -25.0;          % [C] relative to nominal crossing
cfg.attacker.geometryDuration_s = 30.0;              % [C]
% Window sensitivity (review item 5): [onset offset s, duration s] rows
% for the geometry-relative attacker, run as extra strategies.          [C]
cfg.attacker.geometryWindowSensitivity = [-35 30; -25 30; -15 30; -25 10; -25 60];
% RSRP leakage (review item 5): share of the attacker's per-RE power that
% a UE's RSRP estimator picks up. 0 = ideal correlation-based estimator
% (main results); 1 = naive power measurement on RS REs (worst case).
% Stress-tests the RSRP-invariance assumption that D-2 relies on.     [A]
cfg.attacker.rsrpLeakage = 0;                        % [A]
cfg.attacker.rsrpLeakageSensitivity = [0 0.01 0.1 1];% [C]
cfg.attacker.rsrpLeakageStage8 = [0 0.10 0.25 0.50 0.75 1]; % [C] stage-8 sweep (applies to all ADDED interference)
% Attacker positions are placed around the nominal B2 crossing x_B2
% (before / at / after the coverage edge), on the street centre line.  [C]
cfg.attacker.positionOffsetsFromB2_m = [-150 0 150]; % [C] along x
cfg.attacker.positionLateral_m = 0;  


%% 14b. ANTENNA (3GPP TR 38.901 Table 7.3-1) — BASELINE link budget (v3) ====
cfg.channel.useAntennaPattern = true;                                   % [C]
cfg.nr.antenna  = struct('Gmax_dBi',8,'phi3_deg',65,'theta3_deg',65, ...
    'Amax_dB',30,'SLAv_dB',30,'tilt_deg',10,'boresightAz_deg',0);       % [S]/[C]
cfg.lte.antenna = struct('Gmax_dBi',8,'phi3_deg',1e6,'theta3_deg',1e6, ...
    'Amax_dB',30,'SLAv_dB',30,'tilt_deg',0,'boresightAz_deg',0);   % isotropic LTE umbrella (v2-equivalent + uniform 8 dBi)
cfg.attacker.antenna = struct('Gmax_dBi',8,'phi3_deg',65,'theta3_deg',65, ...
    'Amax_dB',30,'SLAv_dB',30,'tilt_deg',0,'boresightAz_deg',[]);       % [] = auto-point at victim
% [C]

%% 15. METRICS AND STATISTICS ===========================================
cfg.metrics.exposurePrimary = 'integrated_SINR_degradation_dB_s';
cfg.metrics.exposureSecondary = 'received_interference_to_noise_dB';
cfg.metrics.energyDefinition = 'received_interference_energy_at_UE';
cfg.statistics.unit = 'trajectory';
cfg.statistics.confidenceLevel = 0.95;
cfg.statistics.bootstrapSamples = 10000;
cfg.statistics.bootstrapSeed = 5026;
cfg.statistics.multiplicity = 'holm';
cfg.statistics.strata = 'speed_mps';
cfg.statistics.decisionTimeCensor_s = cfg.simTime.duration_s;

%% 16. VALIDATION RANGES ================================================
% Reporting ranges of the NR measurement report mapping (TS 38.133
% SS-RSRP: -156..-31 dBm, SS-SINR: -23..40 dB). Values outside are kept
% (no clipping) and their share is recorded in env.metadata.          [S]
cfg.validation.rsrpSanityRange_dBm = [-156 -31];
cfg.validation.sinrSanityRange_dB = [-23 40];
cfg.validation.requireFiniteMeasurements = true;
cfg.validation.requireMonotonicSINRWithInterference = true;

%% 17. OUTPUT ===========================================================
cfg.output.verbose = false;
cfg.output.saveIntermediateFiles = true;

%% 18. LEGACY ALIASES (read by unconverted v1 helpers; remove at row 27) =
cfg.radio.nr = cfg.nr;   cfg.radio.nr.bsPosition_m = cfg.nr.cellPosition_m;
cfg.radio.lte = cfg.lte; cfg.radio.lte.bsPosition_m = cfg.lte.cellPosition_m;
cfg.trajectory = cfg.ue; cfg.trajectory.ueHeight_m = cfg.ue.height_m;
cfg.channel.min2D_distance_m = cfg.scenario.min2DDistance_m;
cfg.channel.environmentHeight_m = cfg.channel.effectiveEnvironmentHeight_m;
cfg.channel.shadowFadingSigma_dB = cfg.channel.shadowFadingStd_dB;
cfg.channel.shadowFadingCorrDist_m = cfg.channel.shadowFadingCorrelationDistance_m;
cfg.channel.smallScaleFadingEnabled = cfg.channel.useSmallScaleFading;
cfg.simTime.rngSeed = cfg.rngSeed;
cfg.calibration.attackFreeOnly = true;
cfg.calibration.required = true;

%% 19. SELF-CHECKS ======================================================
validateConfig(cfg);

end

% ========================================================================
function validateConfig(cfg)
dt = cfg.simTime.dt_s;
assert(dt > 0 && cfg.simTime.duration_s > dt, 'Invalid time grid.');
assert(abs(cfg.mobility.ttt_s/dt - round(cfg.mobility.ttt_s/dt)) < 1e-9, ...
    'TTT must be an integer number of measurement periods.');
assert(cfg.prediction.horizon_s >= cfg.mobility.ttt_s, ...
    'Forecast horizon must cover the TTT (audit D-11).');
assert(cfg.filter.alpha > 0 && cfg.filter.alpha <= 1, 'Invalid L3 alpha.');
mw = [cfg.predictiveMobility.recheckWindow_samples, cfg.predictiveMobility.recheckWindowSweep_samples];
assert(all(mw >= 1 & mw == round(mw) & mw <= round(cfg.mobility.ttt_s/dt) + 1), ...
    'Recheck window must be an integer in 1 .. TTT/dt + 1 samples.');
th = [cfg.mobility.b2.sinrThreshold1_dB, cfg.mobility.b2.sinrThreshold2_dB];
assert(all(mod(2*th,1) == 0) && all(th >= -23 & th <= 40), ...
    'B2 SINR thresholds must be on the 0.5 dB RRC grid within [-23, 40] dB.');
assert(any(strcmpi(cfg.mobility.b2.triggerQuantity,{'SINR','RSRP'})), ...
    'B2 trigger quantity must be SINR or RSRP.');
assert(~cfg.attacker.directFeatureModification, ...
    'The RF attacker must never modify features directly.');
% Seed namespaces must not overlap for any realization id.
bases = sort([cfg.seeds.datasetBase, cfg.seeds.calibrationBase, ...
              cfg.seeds.evaluationBase]);
assert(all(diff(bases) >= cfg.seeds.namespaceWidth * ...
    (1 + max(cell2mat(struct2cell(cfg.seeds.streamOffset))))), ...
    'Seed namespaces overlap (audit D-9).');
assert(cfg.numGroups.dataset    <= cfg.seeds.namespaceWidth && ...
       cfg.numGroups.calibration <= cfg.seeds.namespaceWidth && ...
       cfg.numGroups.evaluation <= cfg.seeds.namespaceWidth, ...
    'Group count exceeds namespace width.');
s = cfg.prediction.split;
assert(s.trainGroups + s.valGroups + s.testGroups == cfg.numGroups.dataset, ...
    'Split sizes must sum to the dataset group count.');
end
