function [outcome, tHO, kSel] = multi_escape_select(servSINR, cand, trigTime, t, p)
% MULTI_ESCAPE_SELECT  Generalized escape set (Defence Method 2).
% ------------------------------------------------------------------------
% VTS with ONE LTE overlay fails under co-illumination (exp75). Here the escape
% set is K candidate targets: after the trigger, admit the EARLIEST candidate
% that is sustained-viable (SINR >= accessSINR for accessDwell) within the access
% window, before the serving link dies. The attacker must jam ALL K candidates
% to force RLF -- turning a single-cell attack into a broadband, multi-cell one
% (cost escalation). If no candidate is viable before the serving link is
% sustained below Qout for T310 -> RLF.
%
% servSINR : [N x 1] serving NR SINR (dB).
% cand     : [N x K] candidate target SINR traces (dB), one column per escape.
% trigTime : scalar (s) when B2 fired (Inf -> never triggered).
% t        : [N x 1] time (s).
% p        : .accessSINR [0], .accessDwell [0.05], .Qout [-8], .T310 [1], .cmdLead [0.03], .T304 [0.2]
% outcome  : 'SUCCESS' | 'RLF' | 'NOTRIG'
% tHO      : completion time (s) or NaN.  kSel : admitted candidate index or NaN.
% ------------------------------------------------------------------------
if nargin<5, p=struct(); end
aS=gd(p,'accessSINR',0); aD=gd(p,'accessDwell',0.05); Qout=gd(p,'Qout',-8);
T310=gd(p,'T310',1); cmdLead=gd(p,'cmdLead',0.03); T304=gd(p,'T304',0.2);
t=t(:); N=numel(t); outcome='NOTRIG'; tHO=NaN; kSel=NaN;
K=size(cand,2);
servDeath = sustained_lt_local(servSINR, Qout, T310, t);     % Inf if never

if ~isfinite(trigTime)
    if isfinite(servDeath), outcome='RLF'; end     % never escaped, serving died
    return;
end
w0 = trigTime + cmdLead; w1 = trigTime + cmdLead + T304;      % access window
% earliest viable candidate across the escape set
bestT=Inf; bestK=NaN;
for k=1:K
    tv = sustained_ge_window(cand(:,k), aS, aD, t, w0, min(w1, iff(isfinite(servDeath),servDeath,t(end))));
    if tv < bestT, bestT=tv; bestK=k; end
end
if isfinite(bestT)
    outcome='SUCCESS'; tHO=bestT; kSel=bestK;
elseif isfinite(servDeath)
    outcome='RLF';
end
end

% ---- local helpers ------------------------------------------------------
function tt=sustained_lt_local(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function tt=sustained_ge_window(x,thr,dwell,t,w0,w1)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t)
    if t(n)<w0 || t(n)>w1, run=0; continue; end
    if x(n)>=thr, run=run+1; else, run=0; end
    if run>=need, tt=t(n); return; end
end
end
function y=iff(c,a,b), if c, y=a; else, y=b; end, end
function v=gd(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
