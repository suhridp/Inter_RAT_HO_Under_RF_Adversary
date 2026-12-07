function gdB = fast_fading_overlay(t, speed_mps, fc_Hz, opts)
% FAST_FADING_OVERLAY  Per-measurement-period small-scale fading gain (dB) to ADD
% to a per-link SINR trace BEFORE L3 filtering, for the fading-robustness study
% (reviewer caveat #2). Self-contained (no toolbox): a sum-of-sinusoids (Clarke/
% Jakes) complex fading process at the UE's true Doppler, Rician by default
% (UMi LOS) with Rayleigh as the worst case.
%
% PHYSICS (why this is the honest model). The measurement/decision grid samples at
% dt = 40 ms (25 Hz), while the Doppler fd = v*fc/c is tens-to-hundreds of Hz --
% far above the grid Nyquist. The measured reference-signal power is the AVERAGE
% received power over the measurement period, so fast fading enters as a
% per-period AVERAGE of |g(t)|^2, not an aliased instantaneous sample. We generate
% the fading at fine (sub-ms) resolution and average |g|^2 within each 40 ms
% period; L3 filtering (tau ~ 288 ms) then averages further. The channel is
% normalised to E[|g|^2]=1, so the MEAN SINR is unchanged and only realistic
% residual variance is injected.
%
% INPUTS
%   t         : [N x 1] measurement-grid time (s).
%   speed_mps : UE speed (m/s) -> Doppler.
%   fc_Hz     : carrier (3.5e9 for NR serving, 1.8e9 for E-UTRA target).
%   opts      : .K_dB  [6]  Rician K (UMi LOS); set -Inf for Rayleigh (worst case)
%               .M     [32] number of scatterers
%               .nSub  [40] sub-samples per measurement period (1 ms at 40 ms dt)
%               .seed  []   reproducibility seed (per-UE, per-link)
% OUTPUT
%   gdB : [N x 1] per-period fading gain in dB (mean ~0; add to SINR_dB).
% ------------------------------------------------------------------------
if nargin<4, opts=struct(); end
K_dB=gd(opts,'K_dB',6); M=gd(opts,'M',32); nSub=gd(opts,'nSub',40); seed=gd(opts,'seed',[]);
c=299792458; fd=speed_mps*fc_Hz/c;
t=t(:); N=numel(t); dt=median(diff(t)); dtSub=dt/nSub;
% deterministic per-UE/per-link realization without disturbing the global stream
if ~isempty(seed), s=RandStream('twister','Seed',mod(seed,2^32)); al=2*pi*rand(s,M,1); ph=2*pi*rand(s,M,1); phi0=2*pi*rand(s);
else, al=2*pi*rand(M,1); ph=2*pi*rand(M,1); phi0=2*pi*rand; end
Klin = isfinite(K_dB)*10^(K_dB/10);           % 0 => Rayleigh
a0=0;                                          % LOS component arrival angle
gdB=zeros(N,1);
for n=1:N
    tsub = (n-1)*dt + ((0:nSub-1)+0.5)*dtSub;          % 1 x nSub sub-sample times
    arg  = 2*pi*fd*(cos(al)*tsub) + ph;                % M x nSub
    gs   = sum(exp(1i*arg),1)/sqrt(M);                 % scatter, E|gs|^2=1
    if Klin>0
        glos = exp(1i*(2*pi*fd*cos(a0)*tsub + phi0));  % LOS, E|glos|^2=1
        g = sqrt(Klin/(Klin+1))*glos + sqrt(1/(Klin+1))*gs;
    else
        g = gs;
    end
    gdB(n) = 10*log10(mean(abs(g).^2));                % per-period averaged power (dB)
end
end
function v=gd(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
