function [P, cfgIR] = interrat_architecture_config(cfg, mode, overrides)
% INTERRAT_ARCHITECTURE_CONFIG  Build the inter-RAT architecture configuration and
% the procedure parameter set for one architecture (change C5', spec section 8).
% ------------------------------------------------------------------------
% mode : 'A1' NR->ng-eNB within 5GC (Xn)      -- TS 38.300 9.3.1
%        'B1' NR->eNB 5GC->EPC, N26 available  -- TS 38.300 9.3.2 (inter-system HO)
%        'B2' NR->eNB 5GC->EPC, N26 unavailable-- redirection
%
% Frozen radio-link values (T304, Qout, T310, access SINR) are READ from cfg so the
% procedure uses the same standardized settings as the rest of the engine; the
% uncalibrated procedure latencies stay [A] abstractions. Every field carries a
% provenance tag [S] standardized / [C] controlled choice / [A] abstraction, and
% values that are not yet established are left NaN (spec rule: do not invent them).
%
%   [P, cfgIR] = interrat_architecture_config(cfg, 'A1')
%   [P, cfgIR] = interrat_architecture_config(cfg, 'B1', struct('T_n26_s',0.04))
%
% P     : params struct for inter_rat_ho_procedure (with .tags).
% cfgIR : the cfg.interRAT architecture record (for logging/provenance).
% ------------------------------------------------------------------------
if nargin < 3, overrides = struct(); end
mode = upper(mode);

% --- architecture record (provenance-tagged) ----------------------------
cfgIR = struct(); cfgIR.tags = struct();
cfgIR.architectureMode = mode;                      cfgIR.tags.architectureMode = '[C]';
switch mode
    case 'A1'
        cfgIR.coreScenario = 'intra5gc'; cfgIR.ranPath = 'Xn'; cfgIR.targetNode = 'ng-eNB';
        cfgIR.n26Available = NaN;                    % not applicable
        cfgIR.losslessSequenceSupport = true;        cfgIR.tags.losslessSequenceSupport = '[S] TS 38.300 9.3.1 (capability)';
    case 'B1'
        cfgIR.coreScenario = '5gc_to_epc'; cfgIR.ranPath = 'N2'; cfgIR.targetNode = 'eNB';
        cfgIR.n26Available = true;                   cfgIR.tags.n26Available = '[C]';
        cfgIR.losslessSequenceSupport = false;       cfgIR.tags.losslessSequenceSupport = '[S] TS 38.300 9.3.2 (not supported)';
        cfgIR.bearerMapping = 'QoSflow_to_ERAB';     cfgIR.tags.bearerMapping = '[A]';
        cfgIR.forwarding = 'direct';                 cfgIR.tags.forwarding = '[C] direct|indirect';
    case 'B2'
        cfgIR.coreScenario = '5gc_to_epc'; cfgIR.ranPath = 'redirect'; cfgIR.targetNode = 'eNB';
        cfgIR.n26Available = false;                  cfgIR.tags.n26Available = '[C]';
        cfgIR.noN26Procedure = 'redirection';        cfgIR.tags.noN26Procedure = '[C]';
        cfgIR.losslessSequenceSupport = false;       cfgIR.tags.losslessSequenceSupport = '[S]';
    otherwise
        error('interrat_architecture_config:mode','unknown mode %s', mode);
end
% service-continuity packet metrics: model not yet established -> NaN (spec rule)
cfgIR.serviceContinuity = struct('interruption_s',NaN,'lostPackets',NaN,'reorderedPackets',NaN);
cfgIR.tags.serviceContinuity = '[A] packet model not established (NaN until defined)';

% --- procedure params ----------------------------------------------------
P = struct();
P.architectureMode = mode;
% frozen radio-link values read from cfg (fall back to the documented values)
P.T304_s        = cfgget(cfg,{{'mobility','t304_s'},{'mobility','T304_s'},{'mobility','ho','t304_s'}}, 0.200);
P.Qout_dB       = cfgget(cfg,{{'mobility','qout_dB'},{'mobility','Qout_dB'},{'rlf','qout_dB'}}, -8.0);
P.T310_s        = cfgget(cfg,{{'mobility','t310_s'},{'mobility','T310_s'},{'rlf','t310_s'}}, 1.0);
P.accessSINR_dB = cfgget(cfg,{{'mobility','accessSinr_dB'},{'mobility','accessSINR_dB'},{'mobility','access','sinr_dB'}}, 0.0);
% uncalibrated [A] latencies (sweepable; NOT standardized)
P.T_decision_s = 0.020; P.T_prep_s = 0.050; P.T_n26_s = 0.030; P.T_cmd_s = 0.010;
P.T_complete_s = 0.020; P.T_redirect_s = 0.100;
P.accessDwell_s = 0.040; P.admitSINR_dB = -3.0; P.admitDwell_s = 0.040;
P.admissionEnabled = true;     % architecture comparison models admission control
% apply overrides
f = fieldnames(overrides); for i=1:numel(f), P.(f{i}) = overrides.(f{i}); end
end

function v = cfgget(cfg, paths, d)
v = d;
for i = 1:numel(paths)
    p = paths{i}; cur = cfg; ok = true;
    for k = 1:numel(p)
        if isstruct(cur) && isfield(cur,p{k}), cur = cur.(p{k}); else, ok=false; break; end
    end
    if ok && ~isempty(cur), v = cur; return; end
end
end
