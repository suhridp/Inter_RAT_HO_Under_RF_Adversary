function test_physics_analytic()
% TEST_PHYSICS_ANALYTIC  Standalone analytic checks of the physical/measurement
% chain, independent of the mobility engine. Run in MATLAB/Octave:
%     >> test_physics_analytic
% Every check is a closed-form value a reviewer can verify by hand, so a PASS
% means the implementation matches the documented model (it does NOT validate
% that the model's assumptions are the right ones -- see EPRE check #5).
%
% Added by the Nov-2026 external code audit. No result in the paper depends on
% this file; it exists so the headline-controlling constants are pinned.
% ------------------------------------------------------------------------
tol = 1e-3; np = 0; nf = 0;
fprintf('== analytic physical-layer checks ==\n');

% 1. L3 coefficient, continuous 40 ms serving chain (fc=4, 200 ms nominal).
a40 = l3_alpha_rel19(4, 0.040, 0.200);
[np,nf] = chk('L3 alpha fc=4 @40ms = 0.1294', a40, 0.1294, 1e-3, np, nf);

% 2. L3 coefficient, gapped 80 ms inter-RAT neighbour chain.
a80 = l3_alpha_rel19(4, 0.080, 0.200);
[np,nf] = chk('L3 alpha fc=4 @80ms = 0.242',  a80, 0.242, 1e-3, np, nf);

% 3. Per-RE thermal noise, 30 kHz SCS, 7 dB NF: -174 + 7 + 10log10(30e3).
Nre = -174 + 7 + 10*log10(30e3);
[np,nf] = chk('per-RE noise (30kHz,NF7) = -122.2 dBm', Nre, -122.23, 0.1, np, nf);

% 4. B2 entering reduction for SINR quantity, Th1=12, Th2=8, Hys=2:
%    (Ms + 2 < 12) AND (Mn - 2 > 8)  <=>  (Ms < 10) AND (Mn > 10).
Ms = [9 11 9  11]'; Mn = [11 11 9 9]';
entry = (Ms + 2 < 12) & (Mn - 2 > 8);
[np,nf] = chk('B2 entry reduces to servSINR<10 & nbrSINR>10', ...
    double(entry'), [1 0 0 0], 1e-9, np, nf);

% 5. EPRE REGIME CHECK (the headline-controlling assumption).
%    The model concentrates rsAllocationFraction (1%) of total received power on
%    the 127 SSS REs: EPRE = Ptot * 0.01/127 per RE. Equal-EPRE (flat) over the
%    1272 NR subcarriers would put Ptot/1272 per RE. The gap is the lever exp74
%    sweeps; it is NOT a bug, but the absolute attack severity is pinned to it.
frac = 0.01; nSSS = 127; nSC = 106*12;             % 1272 NR subcarriers (40 MHz/30 kHz)
model_dB = 10*log10(frac/nSSS);                    % per-RE signal, dB below total
flat_dB  = 10*log10(1/nSC);                         % equal-EPRE per-RE, dB below total
gap_dB   = model_dB - flat_dB;                      % how far below equal-EPRE the model sits
fprintf('   [info] model EPRE = %.1f dB below total; equal-EPRE = %.1f dB; model is %.1f dB LOW\n', ...
    model_dB, flat_dB, gap_dB);
[np,nf] = chk('1%% EPRE is ~10 dB below equal-EPRE (report severity as regime-dependent)', ...
    gap_dB, -10.0, 0.2, np, nf);

% 6. UMi Street-Canyon LOS path loss, TR 38.901 Table 7.4.1-1, PL1 region.
%    fc=3.5 GHz, hBS=10, hUT=1.5, hE=1.0, d2D=100 m (< breakpoint 210 m).
pl35 = umi_los_pathloss(100, 3.5, 10, 1.5, 1.0);
[np,nf] = chk('UMi LOS PL @100m/3.5GHz = 85.31 dB', pl35, 85.314, 0.05, np, nf);

% 7. Same model on the E-UTRA carrier (1.8 GHz, breakpoint 108 m), PL1 region.
pl18 = umi_los_pathloss(100, 1.8, 10, 1.5, 1.0);
[np,nf] = chk('UMi LOS PL @100m/1.8GHz = 79.54 dB', pl18, 79.538, 0.05, np, nf);

% 8. NR SSS resource-element count, TS 38.211 7.4.2.3 (127 contiguous REs).
sss = sss_re_mask(3.5e9, 30e3);
[np,nf] = chk('NR SSS RE count = 127', sss.nRE, 127, 0, np, nf);

% 9. E-UTRA port-0 CRS RE count per slot, TS 36.211 6.10.1.2.
%    100 RB -> 1200 SC; one RE every 6 SC per CRS symbol; 2 symbols (l=0,4) -> 400.
crs = crs_re_mask(1.8e9, 100, 0);
[np,nf] = chk('E-UTRA port-0 CRS RE count (100RB, per slot) = 400', crs.nRE, 400, 0, np, nf);

% 10. RSRQ mapping, TS 38.215/36.214: RSRQ = N*SINR/(SINR+1). At SINR=10 dB, N=100.
Q = meas_quantities_rel19(10, [], 100);
[np,nf] = chk('RSRQ(SINR=10dB,Nrb=100) = 19.59 dB', Q.RSRQ, 19.586, 0.02, np, nf);

% 11. Transmitter-EVM SINR ceiling, 256QAM EVM 3.5% (TS 38.104/36.104): -20log10(evm).
evmCeil = -20*log10(0.035);
[np,nf] = chk('EVM ceiling (256QAM 3.5%%) = 29.12 dB', evmCeil, 29.119, 0.01, np, nf);

% 12. Per-RE thermal noise on the E-UTRA 15 kHz grid, 7 dB NF.
NreLte = -174 + 7 + 10*log10(15e3);
[np,nf] = chk('per-RE noise (15kHz,NF7) = -125.24 dBm', NreLte, -125.239, 0.1, np, nf);

fprintf('== %d passed, %d failed ==\n', np, nf);
if nf>0, error('test_physics_analytic:FAIL','%d analytic checks failed', nf); end
end

function [np,nf] = chk(name, got, want, tol, np, nf)
ok = all(abs(got(:)-want(:)) <= tol);
if ok, fprintf('  PASS  %s\n', name); np=np+1;
else,  fprintf('  FAIL  %s  (got %s, want %s)\n', name, mat2str(got,5), mat2str(want,5)); nf=nf+1; end
end
