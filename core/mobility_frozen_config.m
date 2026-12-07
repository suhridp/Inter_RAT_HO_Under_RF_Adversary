function M = mobility_frozen_config(cfg, overrides)
% MOBILITY_FROZEN_CONFIG  THE one common mobility-controller configuration (roadmap Stage 2:
% "freeze one common mobility engine"). Every mobility experiment consumes this so TTT, MTS, the
% measurement gap, L3 filtering, T304 and the B2 thresholds are identical across comparisons.
% ------------------------------------------------------------------------
% Trigger quantity and return event are DOCUMENTED FACTORS, not frozen: the attack is
% demonstrated under the vulnerable SINR-triggered B2 return, the defence under RSRP-triggering
% and/or B1-absolute return + MTS. M carries the defaults; a driver overrides .triggerQuantity
% ('SINR'|'RSRP'), .returnEvent ('B1'|'B2') and .MTS / .adaptiveMTS per comparison.
%
%   M = mobility_frozen_config(config_expo1())
%   M = mobility_frozen_config(cfg, struct('returnEvent','B1','MTS',3.0))
% ------------------------------------------------------------------------
if nargin<2, overrides=struct(); end
P=interrat_architecture_config(cfg,'A1');
M=struct();
% --- measurement chain (frozen) -----------------------------------------
M.t              = cfg.simTime.timeVector(:);
M.aL3            = 0.1294;      % L3 coeff, fc=4 @ 40 ms continuous serving (l3_alpha_rel19)
M.aL3gap         = 0.242;       % L3 coeff, fc=4 @ 80 ms gapped inter-RAT neighbour
M.gapP           = 0.080;       % measurement-gap repetition period [A, system-model assumption]
M.gapDly         = 0.006;       % measurement delay within the gap
M.ttt            = cg(cfg,{'mobility','ttt_s'},0.320);
% --- Event B2 thresholds + hysteresis (frozen) --------------------------
M.Th1            = cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12);   % serving-leave
M.Th2            = cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);    % neighbour-enter
M.Hys            = cg(cfg,{'mobility','hysteresis_dB'},2);
M.returnMargin   = 3.0;         % B1 absolute-return margin above Th1
% --- procedure / radio-link (frozen, from cfg) --------------------------
M.T304           = P.T304_s;
M.Qout           = P.Qout_dB;
M.T310           = P.T310_s;
M.accessSINR     = P.accessSINR_dB;
M.accessDwell    = 0.040;
M.cmdLead        = P.T_decision_s+P.T_prep_s+P.T_cmd_s;
M.T_PP           = 5.0;         % strict ping-pong window
% --- DOCUMENTED FACTORS (overridable per comparison) --------------------
M.triggerQuantity= 'SINR';      % 'SINR' (vulnerable baseline) | 'RSRP' (F0 foundation)
M.returnEvent    = 'B2';        % 'B2' (symmetric, jam-drivable) | 'B1' (absolute recovery)
M.MTS            = 1.0;         % minimum time of stay (s)
M.adaptiveMTS    = false;       % adaptive early return once NR recovery is sustained
M.recoverThresh_dB = 10.0;      % adaptive: NR target must exceed this
M.recoverDwell_s   = 0.320;     % adaptive: ...sustained for this long, to allow early return
M.nrCellId       = 1;          % single-cell default (multi-cell: v4 uses the per-cell matrices)
M.servCellId     = 1;
% --- provenance ---------------------------------------------------------
M.frozenVersion  = 'mfc-1.0';
f=fieldnames(overrides); for i=1:numel(f), M.(f{i})=overrides.(f{i}); end
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
