function [nrSINR, nrSINR_atk, lteSINR, meta] = w2_all_sinr_relevel(cfg, ue, load, attackReceived_dBm, bgPSD_dBmHz, bgPSDlte_dBmHz, attackMask, lteAttackReceived_dBm, lteAttackMask)
% W2_ALL_SINR_RELEVEL  Resource-element-level per-cell SS-SINR / RS-SINR for
% the W2 multi-cell environment, as a drop-in resource-level analogue of
% w2_all_sinr. Produces the SINR traces that w2_mobility_sequence_unified
% consumes (nrSINR, nrSINR_atk, lteSINR), so the mobility engine is untouched.
%
% Fidelity ceiling: NR SS-SINR on the 127 SSS REs (30 kHz) and LTE RS-SINR on
% the 400 CRS REs (15 kHz). Flat-AWGN jammer, abstracted EPRE desired signal.
% NOT a waveform receiver.
%
% MODELLING CONVENTIONS (explicit — these set the absolute SINR level):
%   (1) Desired reference-signal power is CONCENTRATED on the RS REs:
%       EPRE_W = P_rx,total_W * rsAllocationFraction / nRE   (reference_signal_epre).
%       The 1% allocation is an [A] assumption with ~20 dB leverage — sweep it
%       (run_epre_sensitivity) and never call it standardized.
%   (2) Interference (neighbour cells, EVM self-noise) is WIDEBAND: its PSD =
%       total_power / occupied_carrier_bandwidth, sampled at one RE:
%       I_RE_W = I_total_W * deltaF_RE / carrierBW_Hz.
%   (3) Jammer per RE comes from apply_rf_attack_relevel (PSD x spectral overlap).
%   (4) Multi-cell: explicit neighbours carry inter-cell interference, so pass
%       bgPSD_dBmHz = -Inf (default). The single-cell pilot instead passes the
%       IoT background PSD and has no neighbours.
%   (5) The NR-band jammer does not overlap the LTE carrier, so lteSINR is
%       returned WITHOUT the NR jammer (RAT isolation). A separate LTE-band
%       attack would be applied on the CRS mask the same way.
%
% INPUTS
%   cfg                 : config_expo1() struct
%   ue                  : w2_build_multicell_env output
%                         .nrRSRP_dBm [N x nC] total received power per NR cell
%                         .lteRSRP_dBm [N x 1] total received power, LTE overlay
%   load                : [nC x 1] mean-field activity per NR cell (default floor)
%   attackReceived_dBm  : scalar or [nC x 1] TOTAL received jammer power at the UE
%                         antenna for the attacked serving hypothesis of each cell;
%                         -Inf disables (then nrSINR_atk == nrSINR). Default -Inf.
%   bgPSD_dBmHz         : NR background PSD [dBm/Hz], scalar or [N x 1];
%                         default -Inf (neighbours carry inter-cell interference).
%   bgPSDlte_dBmHz      : LTE background PSD [dBm/Hz]; default -Inf.
%
% OUTPUTS
%   nrSINR     [N x nC] clean per-cell SS-SINR (serving hypothesis per cell)
%   nrSINR_atk [N x nC] per-cell SS-SINR with the full NR jammer on that cell
%   lteSINR    [N x 1]  LTE RS-SINR (NR jammer excluded; see convention 5)
%   meta       struct of masks, per-RE powers and the convention record
%
% Reproduces run_saturation_pilot clean SS-SINR when collapsed to one NR cell
% with bgPSD = cfg.measurement.resourceLevel.backgroundPSD_dBmHz (test T-21).
% -------------------------------------------------------------------------
nC = size(ue.nrRSRP_dBm,2); N = size(ue.nrRSRP_dBm,1);
if nargin < 3 || isempty(load),              load = cfg.w2.loadActivityFloor * ones(nC,1); end
if nargin < 4 || isempty(attackReceived_dBm),attackReceived_dBm = -Inf(nC,1); end
if nargin < 5 || isempty(bgPSD_dBmHz),       bgPSD_dBmHz = -Inf; end
if nargin < 6 || isempty(bgPSDlte_dBmHz),    bgPSDlte_dBmHz = -Inf; end
% attackMask [N x 1]: samples where the jammer is ON. Baking it into the LINEAR
% jammer term BEFORE L3 filtering makes the filter see the real on/off edges
% (the pulsed-jammer fix); default all-ones = persistent (identical to before).
if nargin < 7 || isempty(attackMask), attackMask = true(N,1); end
amask = double(logical(attackMask(:)));
% Optional LTE-BAND attack on the neighbour/target (for delayed/failed HO).
% -Inf disables (then lteSINR_atk == lteSINR); default all-ones mask = persistent.
if nargin < 8 || isempty(lteAttackReceived_dBm), lteAttackReceived_dBm = -Inf; end
if nargin < 9 || isempty(lteAttackMask), lteAttackMask = true(N,1); end
amaskLte = double(logical(lteAttackMask(:)));
load = load(:);
if isscalar(attackReceived_dBm), attackReceived_dBm = attackReceived_dBm*ones(nC,1); end
attackReceived_dBm = attackReceived_dBm(:);
assert(numel(load)==nC && numel(attackReceived_dBm)==nC, 'load and attack must have nC entries.');

% --- resource masks ------------------------------------------------------
sssMask = sss_re_mask(cfg.nr.frequency_GHz*1e9, cfg.nr.ssbSubcarrierSpacing_kHz*1e3, 0);
crsMask = crs_re_mask(cfg.lte.frequency_GHz*1e9, cfg.lte.numRB, cfg.lte.referenceSignal.pci);
dfNr  = sssMask.deltaF_Hz;  nReNr  = sssMask.nRE;
dfLte = crsMask.deltaF_Hz;  nReLte = crsMask.nRE;
nf    = cfg.noise.noiseFigure_dB;
nrBW  = cfg.noise.nrBandwidth_Hz;    % occupied carrier bandwidth (diagnostic def in cfg)
lteBW = cfg.noise.lteBandwidth_Hz;
fracNr  = cfg.nr.referenceSignal.rsAllocationFraction;
fracLte = cfg.lte.referenceSignal.rsAllocationFraction;

% --- per-RE noise (W) ----------------------------------------------------
Nnr_W  = linW(-174 + nf + 10*log10(dfNr));
Nlte_W = linW(-174 + nf + 10*log10(dfLte));

% --- background per-RE (W) from PSD (-Inf -> 0) --------------------------
bgNr_W  = col(linW(bgPSD_dBmHz)    * dfNr,  N);
bgLte_W = col(linW(bgPSDlte_dBmHz) * dfLte, N);

% --- transmitter EVM self-noise (TS 38.104 / TS 36.104, 256QAM EVM 3.5%): caps
%     SS/RS-SINR at -20log10(evm) = 29.1 dB, keeping RS-SINR within the TS 38.133
%     reporting range. Modeled as signal-proportional per-RE noise, imp_RE =
%     evm^2 * Sre, added to BOTH clean and attacked denominators. Gated by
%     cfg.impairments.evm.enabled (default true); disable it to reproduce the
%     no-EVM saturation pilot (test T-21).
evmOn  = isfield(cfg,'impairments') && isfield(cfg.impairments,'evm') && cfg.impairments.evm.enabled;
evmNr2 = 0; evmLte2 = 0;
if evmOn, evmNr2 = cfg.impairments.evm.nr^2; evmLte2 = cfg.impairments.evm.lte^2; end

% --- desired per-RE EPRE (W): P_total * frac / nRE -----------------------
% NAMING CAVEAT (audit): ue.nrRSRP_dBm holds TOTAL received wideband power
% (txPower - PL + shadow + antenna from w2_build_multicell_env), NOT per-RE
% RSRP. It is only called "RSRP" historically. Sre below concentrates a frac
% (=1% [A]) of that total onto the nRE reference REs. Equal-EPRE (flat over all
% NR subcarriers) would instead put ~nRE/nSC ~ 10% of total on these REs, i.e.
% ~10 dB higher per-RE signal; the 1% choice therefore sits ~10 dB BELOW
% equal-EPRE and sets the absolute attack severity (swept in run_exp74).
Pnr = linW(ue.nrRSRP_dBm);                 % [N x nC] W TOTAL received per cell (see caveat)
Sre = Pnr * (fracNr / nReNr);              % [N x nC] W desired per RE

% --- jammer per-RE (W) per cell (flat over SSS for full overlap) ---------
jamRE_W = zeros(1,nC);
for c = 1:nC
    if isfinite(attackReceived_dBm(c))
        iRE = apply_rf_attack_relevel(sssMask, attackReceived_dBm(c), ...
            cfg.attacker.nrBandwidth_MHz*1e6, cfg.attacker.nrCenterFrequency_GHz*1e9);
        jamRE_W(c) = mean(iRE);            % per-RE watts (flat across hit REs)
    end
end

% --- per-cell SINR -------------------------------------------------------
nrSINR = zeros(N,nC); nrSINR_atk = zeros(N,nC);
for c = 1:nC
    neigh_W = zeros(N,1);
    for k = 1:nC
        if k==c, continue; end
        neigh_W = neigh_W + load(k) * Pnr(:,k);     % wideband neighbour total (W)
    end
    neighRE_W = neigh_W * (dfNr / nrBW);            % sampled onto one RE
    denomClean = Nnr_W + bgNr_W + neighRE_W + evmNr2*Sre(:,c); % [N x 1] W (incl. EVM self-noise)
    nrSINR(:,c)     = 10*log10(Sre(:,c) ./ denomClean);
    nrSINR_atk(:,c) = 10*log10(Sre(:,c) ./ (denomClean + jamRE_W(c)*amask));  % jammer gated per mask (pre-L3)
end

% --- LTE RS-SINR. NR-band jammer excluded (RAT isolation); an optional LTE-band
%     jammer degrades the neighbour/target (delayed/failed HO). The LTE jammer is
%     modelled as a flat emitter whose PSD over the occupied LTE bandwidth is
%     sampled at one CRS RE [A], baked in the linear domain before L3 filtering.
Plte   = linW(ue.lteRSRP_dBm);
SreLte = Plte * (fracLte / nReLte);
denomLte = Nlte_W + bgLte_W + evmLte2*SreLte;
lteSINR = 10*log10(SreLte ./ denomLte);
% HARMONIZED LTE jammer accounting (review): use the SAME PSD x spectral-overlap method as
% the NR path (apply_rf_attack_relevel), and the ATTACKER's LTE bandwidth/centre
% (cfg.attacker.lteBandwidth_MHz, not the carrier diagnostic BW). The NR/LTE bandwidths stay
% physically different (NR 7.2 MHz SSB-compact vs LTE 20 MHz CRS-distributed) -- that is a
% real asymmetry, not an implementation one; only the accounting METHOD is now identical.
jamLteRE_W = 0;
if isfinite(lteAttackReceived_dBm)
    if isfield(crsMask,'frequency_Hz')
        iRElte = apply_rf_attack_relevel(crsMask, lteAttackReceived_dBm, ...
            cfg.attacker.lteBandwidth_MHz*1e6, cfg.attacker.lteCenterFrequency_GHz*1e9);
        jamLteRE_W = mean(iRElte);
    else   % fallback: same PSD-per-RE form, attacker LTE bandwidth (full in-band overlap)
        jamLteRE_W = linW(lteAttackReceived_dBm) * (dfLte / (cfg.attacker.lteBandwidth_MHz*1e6));
    end
end
lteSINR_atk = 10*log10(SreLte ./ (denomLte + jamLteRE_W*amaskLte));

% --- Layer-3 filtering (TS 38.331 5.5.3.2), exponential, on the measured SS/RS-
%     SINR streams [A]: F_n = (1-a) F_{n-1} + a M_n, a = cfg.measurement.l3Filter.alpha.
%     Clean and attacked traces are filtered independently -- exact for an attack
%     present throughout the window, an approximation at pulse edges. Gated by
%     cfg.measurement.l3Filter.enabled (default on).
if isfield(cfg,'measurement') && isfield(cfg.measurement,'l3Filter') ...
        && isfield(cfg.measurement.l3Filter,'enabled') && cfg.measurement.l3Filter.enabled
    aL3 = cfg.measurement.l3Filter.alpha;
    nrSINR = l3filt(nrSINR, aL3); nrSINR_atk = l3filt(nrSINR_atk, aL3);
    lteSINR = l3filt(lteSINR, aL3); lteSINR_atk = l3filt(lteSINR_atk, aL3);
end

% --- metadata ------------------------------------------------------------
meta = struct();
meta.sssMask = sssMask; meta.crsMask = crsMask;
meta.perRE_noise_dBm = struct('nr', -174+nf+10*log10(dfNr), 'lte', -174+nf+10*log10(dfLte));
meta.rsAllocationFraction = struct('nr', fracNr, 'lte', fracLte);
meta.jammerPerRE_dBm = toDbm(jamRE_W(:));
meta.lteSINR_atk = lteSINR_atk;                 % LTE RS-SINR under the LTE-band attack
meta.jammerLtePerRE_dBm = toDbm(jamLteRE_W);
meta.bgPSD_dBmHz = bgPSD_dBmHz;
meta.convention = ['desired=EPRE concentrated (frac/nRE); interference=wideband PSD sampled at RE; ' ...
    'jammer=PSD x overlap; NR jammer excluded from LTE (RAT isolation)'];
meta.evmCeiling_dB = -20*log10(cfg.impairments.evm.nr);     % 29.1 dB at EVM 3.5% (if enabled)
meta.evmEnabled = evmOn;
if isfield(cfg,'measurement') && isfield(cfg.measurement,'l3Filter') && isfield(cfg.measurement.l3Filter,'enabled')
    meta.l3Enabled = cfg.measurement.l3Filter.enabled; meta.l3alpha = cfg.measurement.l3Filter.alpha;
end
meta.isWaveformLevel = false;
end

% ---- helpers ------------------------------------------------------------
function Y = l3filt(X, a)
Y = X; for n = 2:size(X,1), Y(n,:) = (1-a)*Y(n-1,:) + a*X(n,:); end   % TS 38.331 L3 recursion
end
function w = linW(dbm), w = 10.^((dbm-30)/10); end          % dBm->W, -Inf->0
function d = toDbm(w), d = -Inf(size(w)); p = w>0; d(p) = 10*log10(w(p))+30; end
function v = col(x,N), x = x(:); if isscalar(x), v = repmat(x,N,1); else, v = x; end, end
