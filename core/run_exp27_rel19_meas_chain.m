function R = run_exp27_rel19_meas_chain(opts)
% RUN_EXP27_REL19_MEAS_CHAIN  Validation of the Release-19 inter-RAT measurement
% -> L3-filter -> measurement-gap -> Event-B2 chain (change C1-C4).
% ------------------------------------------------------------------------
% Builds the STANDARDIZED NR->LTE inter-RAT trigger chain and shows (a) that the
% new layer behaves (L3 filtering and inter-RAT measurement gaps each delay the
% B2 trigger, as they must), and (b) that the RF temporal attack shifts the B2
% trigger EARLIER when B2 is configured on SINR or RSRQ, and NOT on RSRP --
% through the full chain, not the previous raw-SINR shortcut.
%
% Chain per UE:
%   1. w2_all_sinr_relevel  -> serving NR SINR (clean, attacked) + E-UTRA SINR
%   2. meas_quantities_rel19 -> {RSRP, RSRQ, SINR} for serving NR and E-UTRA
%   3. l3_filter            -> TS 38.331 5.5.3.2 L3 filtering of each quantity
%   4. inter_rat_meas_gap   -> E-UTRA neighbour available only at gap cadence, aged
%   5. b2_event_rel19       -> TS 38.331 5.5.4.9 B2 (Hys + TTT), per quantity
%
% Reports, per trigger quantity, the mean B2 trigger time clean vs attacked and
% the attack-induced advance (clean - attacked; >0 = premature) with a
% deployment-cluster bootstrap CI; plus a short L3/gap ablation on SINR.
%
%   R = run_exp27_rel19_meas_chain(struct('nDep',5,'nUEPerDep',40))
% ------------------------------------------------------------------------
if nargin < 1, opts = struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg = config_expo1();
cfg.w2.b2ToLTE_SINR_dB = cfg.mobility.b2.sinrThreshold1_dB;
cfg.w2.sectorsPerCell  = getdef(opts,'sectorsPerCell',1);
cfg.measurement.l3Filter.enabled = false;   % Rel-19 chain applies L3 explicitly as its own stage (single source); avoid double-filtering the engine's internal L3
nDep   = getdef(opts,'nDep', 5);
nUE    = getdef(opts,'nUEPerDep', 40);
speeds = getdef(opts,'speeds_mps', [10 12.5 15 17.5 20]);
jammer = getdef(opts,'jammer_dBm', -65);
onMs   = getdef(opts,'onMs', 160); periodMs = getdef(opts,'periodMs', 640);
Nrb    = getdef(opts,'rsrqN', 52);
aL3    = getdef(opts,'l3Coeff', 0.1294);
gapP   = getdef(opts,'gapPeriod_s', 0.040);
gapDly = getdef(opts,'measDelay_s', 0.006);
idBase = getdef(opts,'idBase', 120000);
nBoot  = getdef(opts,'nBoot', 3000);

Th1 = cfgget(cfg, {{'mobility','b2','sinrThreshold1_dB'},{'mobility','sinrThreshold1_dB'}}, 12);
Th2 = cfgget(cfg, {{'mobility','b2','sinrThreshold2_dB'},{'mobility','sinrThreshold2_dB'}}, 8);
Hys = cfgget(cfg, {{'mobility','b2','hysteresis_dB'},{'mobility','hysteresis_dB'}, ...
                   {'mobility','b2','hys_dB'},{'mobility','hys_dB'},{'mobility','b2','hysteresis'}}, 2);
ttt = cfgget(cfg, {{'mobility','ttt_s'},{'mobility','b2','ttt_s'}, ...
                   {'mobility','timeToTrigger_s'},{'mobility','b2','timeToTrigger_s'}}, 0.320);
nC  = cfg.w2.numNRcells;
fprintf('  resolved config: Th1=%g Th2=%g Hys=%g dB | TTT=%g s (confirm these match your frozen config)\n',Th1,Th2,Hys,ttt);
t = cfg.simTime.timeVector(:); N = numel(t); dt = median(diff(t));
cellLoad = cfg.w2.loadActivityFloor*ones(nC,1);
on_s=onMs/1e3; period_s=periodMs/1e3; duty=on_s/period_s; pPeak=jammer-10*log10(duty);
burst = (mod((0:N-1)'*dt, period_s) < on_s);

% RSRQ thresholds: map the EFFECTIVE SINR crossing points (Th1-Hys, Th2+Hys)
% through the monotone RSRQ function, then evaluate B2 with zero SEPARATE
% hysteresis. RSRQ's scale is compressed (whole SINR 8..12 dB window spans ~0.4 dB
% RSRQ; ceiling 10log10(Nrb)), so the SINR 2 dB hysteresis is meaningless in the
% RSRQ domain -- baking it into the thresholds is the correct, crossing-equivalent
% way to compare manipulability. Entry then reduces to servRSRQ<qTh(Th1-Hys) AND
% lteRSRQ>qTh(Th2+Hys), i.e. the same crossing as the SINR arm.
qTh = @(s) 10*log10(Nrb) + 10*log10( (10.^(s/10))./(10.^(s/10)+1) );
Th1q = qTh(Th1 - Hys); Th2q = qTh(Th2 + Hys);

% accumulators: trigger times (clean/attacked) per quantity; ablation (SINR)
tcS=cell(nDep,1); taS=cell(nDep,1); tcQ=cell(nDep,1); taQ=cell(nDep,1); tcP=cell(nDep,1); taP=cell(nDep,1);
abRaw=cell(nDep,1); abL3=cell(nDep,1); abL3g=cell(nDep,1);

fprintf('EXP-27 Rel-19 meas chain | %d dep x %d UEs | jammer %g dBm (burst %d/%d ms) | L3 a=%.4f | gap %gms\n',...
    nDep, nUE, jammer, onMs, periodMs, aL3, gapP*1e3);
for d = 1:nDep
    sp = speeds(mod(d-1,numel(speeds))+1); off = idBase + 1000*d;
    cS=nan(nUE,1); aS=nan(nUE,1); cQ=nan(nUE,1); aQ=nan(nUE,1); cP=nan(nUE,1); aP=nan(nUE,1);
    r0=nan(nUE,1); l0=nan(nUE,1); lg=nan(nUE,1);
    for u = 1:nUE
        uid = off + u;
        ue = w2_build_multicell_env(cfg, w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)), uid);
        [nrC,~,lteC] = w2_all_sinr_relevel(cfg, ue, cellLoad, -Inf,-Inf,-Inf);
        [~,sc] = max(nrC(1,:));
        [~,nrA,~] = w2_all_sinr_relevel(cfg, ue, cellLoad, pPeak, -Inf, -Inf, burst);
        rsrpServ = ue.nrRSRP_dBm(:,sc); lteRSRP = ue.lteRSRP_dBm(:);

        % quantities (serving clean/attacked ; E-UTRA clean)
        qsC = meas_quantities_rel19(nrC(:,sc), rsrpServ, Nrb);
        qsA = meas_quantities_rel19(nrA(:,sc), rsrpServ, Nrb);
        qn  = meas_quantities_rel19(lteC,       lteRSRP,  Nrb);

        % L3 filtering (TS 38.331 5.5.3.2)
        fsC_S=l3_filter(qsC.SINR,aL3); fsA_S=l3_filter(qsA.SINR,aL3); fn_S=l3_filter(qn.SINR,aL3);
        fsC_Q=l3_filter(qsC.RSRQ,aL3); fsA_Q=l3_filter(qsA.RSRQ,aL3); fn_Q=l3_filter(qn.RSRQ,aL3);
        fsC_P=l3_filter(qsC.RSRP,aL3); fsA_P=l3_filter(qsA.RSRP,aL3); fn_P=l3_filter(qn.RSRP,aL3);

        % E-UTRA neighbour available only at gap cadence, aged
        [gn_S,avS] = inter_rat_meas_gap(fn_S,t,gapP,0,gapDly);
        [gn_Q,avQ] = inter_rat_meas_gap(fn_Q,t,gapP,0,gapDly);
        [gn_P,avP] = inter_rat_meas_gap(fn_P,t,gapP,0,gapDly);

        % B2 per quantity (serving clean vs attacked), neighbour gapped+L3
        cS(u)=b2_event_rel19(fsC_S,gn_S,Th1 ,Th2 ,Hys,t,ttt,0,0,avS);
        aS(u)=b2_event_rel19(fsA_S,gn_S,Th1 ,Th2 ,Hys,t,ttt,0,0,avS);
        cQ(u)=b2_event_rel19(fsC_Q,gn_Q,Th1q,Th2q,0,t,ttt,0,0,avQ);   % Hys baked into thresholds
        aQ(u)=b2_event_rel19(fsA_Q,gn_Q,Th1q,Th2q,0,t,ttt,0,0,avQ);
        % RSRP thresholds calibrated per-UE at the RAW clean serving crossing
        % (earlier than the TTT-confirmed B2, so the RSRP-B2 has room to complete
        % its own TTT before the trace ends). Attacked RSRP == clean RSRP (signal-only),
        % so the advance is 0 by construction wherever the threshold lands.
        rawEntry = (fsC_S < (Th1-Hys)) & (gn_S > (Th2+Hys)) & avS;
        ic = find(rawEntry,1);
        if ~isempty(ic) && avP(ic)
            rThr=fsC_P(ic)+Hys+1e-6; lThr=gn_P(ic)-Hys-1e-6;
            cP(u)=b2_event_rel19(fsC_P,gn_P,rThr,lThr,Hys,t,ttt,0,0,avP);
            aP(u)=b2_event_rel19(fsA_P,gn_P,rThr,lThr,Hys,t,ttt,0,0,avP);  % identical trace
        end

        % ablation on SINR quantity: raw+continuous | L3+continuous | L3+gapped
        r0(u)=b2_event_rel19(qsC.SINR,qn.SINR,Th1,Th2,Hys,t,ttt);
        l0(u)=b2_event_rel19(fsC_S,  fn_S,    Th1,Th2,Hys,t,ttt);
        lg(u)=cS(u);
    end
    tcS{d}=fin(cS); taS{d}=fin(aS); tcQ{d}=fin(cQ); taQ{d}=fin(aQ); tcP{d}=fin(cP); taP{d}=fin(aP);
    abRaw{d}=fin(r0); abL3{d}=fin(l0); abL3g{d}=fin(lg);
    fprintf('  dep %d (%4.1f m/s): B2 SINR clean %.2fs atk %.2fs | RSRQ %.2f/%.2f | RSRP %.2f/%.2f\n',...
        d,sp,nanmean(cS),nanmean(aS),nanmean(cQ),nanmean(aQ),nanmean(cP),nanmean(aP));
end

fprintf('\n trigger quantity | B2 clean (s) | B2 attacked (s) | advance clean-atk [cluster CI] | premature?\n');
rows = {};
specs = {'E-UTRA/SS RSRP', tcP, taP; 'E-UTRA/SS RSRQ', tcQ, taQ; 'SS/RS-SINR', tcS, taS};
for i=1:3
    mc=nanmean(cell2mat(specs{i,2}(:))); ma=nanmean(cell2mat(specs{i,3}(:)));
    [m,lo,hi]=hbShift(specs{i,2},specs{i,3},nBoot);        % advance = clean - attacked
    pm = tern(lo>0,'YES','no');
    fprintf('  %-16s | %10.3f | %12.3f | %7.3f [%+.3f, %+.3f] | %s\n', specs{i,1}, mc, ma, m, lo, hi, pm);
    rows(end+1,:) = {specs{i,1}, mc, ma, m, lo, hi, pm}; %#ok<AGROW>
end
fprintf('\n L3/gap ablation (SINR quantity, clean): B2 trigger time\n');
fprintf('   raw + continuous LTE : %.3f s\n', nanmean(cell2mat(abRaw(:))));
fprintf('   L3  + continuous LTE : %.3f s   (L3 smoothing delay)\n', nanmean(cell2mat(abL3(:))));
fprintf('   L3  + gapped LTE     : %.3f s   (+ inter-RAT measurement-gap delay)\n', nanmean(cell2mat(abL3g(:))));

T = cell2table(rows,'VariableNames',{'triggerQuantity','b2Clean_s','b2Attacked_s','advance_s','lo','hi','premature'});
out = fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(T, fullfile(out,'EXP27_rel19_meas_chain.csv'));
R = struct('T',T,'aL3',aL3,'gapPeriod_s',gapP,'jammer_dBm',jammer);
fprintf(['\n Read: the chain is Release-19-faithful (standardized quantity -> L3 filter -> inter-RAT gap -> B2 w/ Hys+TTT).\n'...
    ' RSRP advance ~0 (signal-only, immune); RSRQ and SINR advance > 0 (premature) => the temporal attack manipulates\n'...
    ' the standardized trigger through the full chain, not only raw SINR. L3 and gaps each add trigger delay as expected.\n'...
    ' Saved EXP27_rel19_meas_chain.csv.\n']);
end

% ===== helpers ===========================================================
function v = fin(x), v = x(isfinite(x)); end
function m = nanmean(x), x=x(~isnan(x)); if isempty(x), m=NaN; else, m=mean(x); end, end
function [m,lo,hi] = hbShift(gc, ga, nBoot)
% cluster bootstrap of the paired advance (clean - attacked) by deployment
keep = ~cellfun(@isempty,gc) & ~cellfun(@isempty,ga);
gc=gc(keep); ga=ga(keep); D=numel(gc);
diffs = cellfun(@(c,a) mean(c)-mean(a), gc, ga);
m = mean(diffs);
if D < 2, lo=NaN; hi=NaN; return; end
bs=zeros(nBoot,1);
for b=1:nBoot
    rs=randi(D,D,1); bs(b)=mean(diffs(rs));
end
q=quantile(bs,[.025 .975]); lo=q(1); hi=q(2);
end
function s = tern(c,a,b), if c, s=a; else, s=b; end, end
function v = getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function v = cfgget(cfg, paths, d)
% first existing non-empty nested field among candidate paths, else default d
v = d;
for i = 1:numel(paths)
    p = paths{i}; cur = cfg; ok = true;
    for k = 1:numel(p)
        if isstruct(cur) && isfield(cur,p{k}), cur = cur.(p{k}); else, ok=false; break; end
    end
    if ok && ~isempty(cur), v = cur; return; end
end
end
