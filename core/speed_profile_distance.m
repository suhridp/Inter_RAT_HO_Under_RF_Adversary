function [s, v] = speed_profile_distance(profile, t)
% SPEED_PROFILE_DISTANCE  (canonical_project_v2, stage 10)
% -------------------------------------------------------------------------
% Exact distance travelled and speed for a piecewise-linear speed profile.
%   profile.t : breakpoint times, ascending, profile.t(1) = 0       [s]
%   profile.v : speeds at the breakpoints (>= 0); held after the last [m/s]
%   t         : query times (>= 0)
% Between breakpoints the speed is linear in time, so the distance is the
% exact integral (no discretisation error).
%
%   [s, v] = speed_profile_distance(profile, t)
% -------------------------------------------------------------------------
tk = profile.t(:); vk = profile.v(:);
assert(numel(tk) == numel(vk) && numel(tk) >= 1 && tk(1) == 0 && all(diff(tk) > 0) && all(vk >= 0), ...
    'speed_profile_distance:profile', 'Invalid speed profile.');
sk = [0; cumsum(diff(tk) .* (vk(1:end-1) + vk(2:end)) / 2)];
ak = [diff(vk) ./ diff(tk); 0];                 % acceleration on each segment
t = t(:);
j = discretize(t, [tk; Inf]);
assert(~any(isnan(j)), 'speed_profile_distance:time', 'Query times must be >= 0.');
tau = t - tk(j);
v = vk(j) + ak(j) .* tau;
s = sk(j) + vk(j) .* tau + ak(j) .* tau.^2 / 2;
end
