function cfg = config_expo1()
% CONFIG_EXPO1  Additive EXP-01 Option-A configuration (pre-registration v1.6).
% The frozen environment_config.m is called as a base and is NOT modified.
% The EXP-01 driver explicitly selects this configuration.
%
% Fidelity ceiling: frequency-domain resource-element-level SS-SINR / RS-SINR
% on NR SSS and LTE CRS masks. This is NOT a waveform receiver.
cfg = environment_config();

cfg.version = 'EXP01-OptionA-v1.6';
cfg.createdFrom = 'environment_config.m + additive config_expo1 overrides';

% Release-19 carrier numerology selected for EXP-01.
cfg.nr.bandwidth_MHz = 40;
cfg.nr.subcarrierSpacing_kHz = 30;
cfg.nr.numPRB = 106;                 % 40 MHz @ 30 kHz, TS 38.104 Table 5.3.2-1
cfg.nr.ssbSubcarrierSpacing_kHz = 30; % n78 SSB Case C
cfg.nr.ssbBandwidth_MHz = 7.2;       % nominal 240 x 30 kHz SSB span
cfg.nr.referenceSignal.name = 'NR_SSS';
cfg.nr.referenceSignal.pci = 0;      % SSS sequence identity is not synthesized here
cfg.nr.referenceSignal.rsAllocationFraction = 0.01; % [A] per-symbol conducted-power fraction

cfg.lte.bandwidth_MHz = 20;
cfg.lte.numRB = 100;
cfg.lte.referenceSignal.name = 'LTE_CRS';
cfg.lte.referenceSignal.pci = 0;     % ν_shift = PCI mod 6
cfg.lte.referenceSignal.rsAllocationFraction = 0.01; % [A] per-CRS-symbol power fraction

% Per-RE thermal noise is calculated from kT, NF and Δf_RE by the new module.
% Keep whole-carrier noise powers only for diagnostic/sanity reporting.
cfg.noise.nrBandwidth_Hz = cfg.nr.numPRB * 12 * cfg.nr.subcarrierSpacing_kHz * 1e3;
cfg.noise.lteBandwidth_Hz = cfg.lte.numRB * 12 * 15e3;
cfg.noise.bandwidthDefinition = 'whole-carrier diagnostic only; per-RE noise used for SS-SINR/RS-SINR';

cfg.measurement.resourceLevel.enabled = true;
cfg.measurement.resourceLevel.fidelity = ...
    'SSS/CRS resource-element-level flat-AWGN interference model; not waveform receiver';
cfg.measurement.resourceLevel.isWaveformLevel = false;
cfg.measurement.resourceLevel.noiseFigure_dB = cfg.noise.noiseFigure_dB;
cfg.measurement.resourceLevel.nrDeltaF_Hz = 30e3;
cfg.measurement.resourceLevel.lteDeltaF_Hz = 15e3;
cfg.measurement.resourceLevel.backgroundPSD_dBmHz = -174 + cfg.noise.noiseFigure_dB + 6; % [A] 6 dB IoT PSD above thermal

% Attacker link and controlled received-power parameterization.
% Driver chooses received power at UE antenna; no EIRP/geometry conversion
% is mixed into the primary dose-response sweep.
cfg.attacker.pathlossModel = 'TR_38.901_UMi_SC_LOS';
cfg.attacker.pathlossVersion = 'V19.5.0';
cfg.attacker.parameterization = 'received_power_grid_at_UE_antenna';
cfg.attacker.receivedPowerGrid_dBm = -140:5:-70; % pilot only; T-20 freezes final grid
cfg.attacker.nrCenterFrequency_GHz = cfg.nr.frequency_GHz;
cfg.attacker.nrBandwidth_MHz = 7.2;
cfg.attacker.lteCenterFrequency_GHz = cfg.lte.frequency_GHz;
cfg.attacker.lteBandwidth_MHz = 20.0;

% Explicitly freeze topology in the EXP-01 driver: W2 19-cell / 60-UE.
cfg = w2_config(cfg);
cfg.w2.nRings = 2;
cfg.w2.isd_m = 200;
cfg.w2.numUE = 60;
cfg.w2.ueDropRadius_m = cfg.w2.isd_m * (cfg.w2.nRings + 0.5);
cfg.w2.prbPerCell = cfg.nr.numPRB;
cfg.w2.attackParameterization = 'received_power_grid_at_UE_antenna';
cfg.w2.numNRcells = 19;
assert(cfg.w2.numNRcells == 19 && cfg.w2.numUE == 60);

% Existing predictor/calibration artefacts are not compatible with this
% measurement/numerology change; retraining/recalibration is mandatory.
cfg.prediction.requiresRetraining = true;
cfg.prediction.compatibleWithExistingPredictor = false;
cfg.mobility.requiresRecalibration = true;

% Explicit modelling declarations.
cfg.exp01 = struct();
cfg.exp01.id = 'EXP-01-Option-A';
cfg.exp01.preregistrationVersion = '1.6';
cfg.exp01.topology = 'W2: 19 NR cells (two hex rings), 60 UEs, one LTE overlay';
cfg.exp01.attackParameterization = 'received-power grid at UE antenna';
cfg.exp01.channel = 'TR 38.901 UMi Street-Canyon LOS path loss only; flat-AWGN jammer';
cfg.exp01.fidelityCeiling = ...
    'resource-element-level SSS/CRS interference; no waveform receiver or channel estimation';
end
