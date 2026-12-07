function trajectory = generate_trajectory(cfg, trajCfg)
% GENERATE_TRAJECTORY
% -------------------------------------------------------------------------
% Generate a deterministic straight-line UE trajectory.
%
% PURPOSE
% -------------------------------------------------------------------------
% Converts realization-specific mobility parameters into sampled UE
% positions and velocities.
%
% INPUTS
% -------------------------------------------------------------------------
% cfg
%       Master simulation configuration.
%
% trajCfg
%       Output of trajectory_config(cfg, realizationId).
%
% OUTPUT
% -------------------------------------------------------------------------
% trajectory
%       trajectory.time_s
%       trajectory.position_m
%       trajectory.velocity_mps
%       trajectory.speed_mps
%       trajectory.direction_deg
%       trajectory.realizationId
%
% MODELING STATUS
% -------------------------------------------------------------------------
% [A] Straight-line mobility is an experiment-design assumption.
% [A] Speed/direction distributions are simulation choices.
% [S] No claim is made that this represents standardized UE mobility.
%
% -------------------------------------------------------------------------

%% ========================================================================
% 1. VALIDATION
% ==========================================================================

if nargin < 2
    error('generate_trajectory requires cfg and trajCfg.');
end

if ~isstruct(cfg)
    error('cfg must be a structure.');
end

if ~isstruct(trajCfg)
    error('trajCfg must be a structure.');
end

requiredFields = { ...
    'initialPosition_m', ...
    'speed_mps', ...
    'direction_deg'};

for k = 1:numel(requiredFields)

    if ~isfield(trajCfg, requiredFields{k})

        error( ...
            'trajCfg.%s is required.', ...
            requiredFields{k});

    end

end

%% ========================================================================
% 2. SIMULATION TIME
% ==========================================================================

if ~isfield(cfg, 'simTime')
    error('cfg.simTime is required.');
end

if ~isfield(cfg.simTime, 'dt_s')
    error('cfg.simTime.dt_s is required.');
end

if ~isfield(cfg.simTime, 'duration_s')
    error('cfg.simTime.duration_s is required.');
end

dt = cfg.simTime.dt_s;
duration = cfg.simTime.duration_s;

if dt <= 0
    error('Simulation timestep must be positive.');
end

if duration <= 0
    error('Simulation duration must be positive.');
end

%% ========================================================================
% 3. CREATE TIME VECTOR
% ==========================================================================

numSamples = ...
    round(duration / dt) + 1;

time_s = ...
    (0:numSamples-1).' * dt;

% Force the final sample to the configured duration when numerical
% round-off permits it.

if abs(time_s(end) - duration) > max(1e-10, 1e-8 * duration)

    time_s = ...
        linspace(0, duration, numSamples).';

end

%% ========================================================================
% 4. MOBILITY PARAMETERS
% ==========================================================================

initialPosition = ...
    trajCfg.initialPosition_m(:).';

speed = ...
    trajCfg.speed_mps;

direction_deg = ...
    trajCfg.direction_deg;

if numel(initialPosition) ~= 2
    error('initialPosition_m must contain [x y].');
end

if speed < 0
    error('speed_mps cannot be negative.');
end

% v2 stage 10: optional piecewise-linear speed profile along the fixed
% heading (trajCfg.speedProfile.t / .v). Without it the original
% constant-velocity code below runs unchanged.
hasProfile = isfield(trajCfg, 'speedProfile') && ~isempty(trajCfg.speedProfile);

if hasProfile
    direction_rad = deg2rad(direction_deg);
    u = [cos(direction_rad), sin(direction_rad)];
    [distanceTraveled_m, speed_mps] = speed_profile_distance(trajCfg.speedProfile, time_s);
    position_m = initialPosition + distanceTraveled_m * u;
    velocity_mps = speed_mps * u;
    velocity = velocity_mps(1,:);
    if any(~isfinite(position_m(:))) || any(diff(distanceTraveled_m) < -1e-12)
        error('Speed-profile trajectory is invalid.');
    end
else
    %% ========================================================================
    % 5. VELOCITY VECTOR
    % ==========================================================================

    direction_rad = ...
        deg2rad(direction_deg);

    velocity = [ ...
        speed * cos(direction_rad), ...
        speed * sin(direction_rad)];

    %% ========================================================================
    % 6. POSITION GENERATION
    % ==========================================================================

    %
    % Constant-velocity motion:
    %
    %   p(t) = p0 + v*t
    %

    position_m = ...
        initialPosition ...
        + time_s * velocity;

    %% ========================================================================
    % 7. VELOCITY ARRAY
    % ==========================================================================

    velocity_mps = ...
        repmat(velocity, numSamples, 1);

    speed_mps = ...
        sqrt(sum(velocity_mps.^2, 2));

    %% ========================================================================
    % 8. DISTANCE TRAVELED
    % ==========================================================================

    distanceTraveled_m = ...
        speed * time_s;
end

%% ========================================================================
% 9. OUTPUT STRUCTURE
% ==========================================================================

trajectory = struct();

trajectory.time_s = ...
    time_s;

trajectory.position_m = ...
    position_m;

trajectory.velocity_mps = ...
    velocity_mps;

trajectory.speed_mps = ...
    speed_mps;

trajectory.direction_deg = ...
    direction_deg;

trajectory.distanceTraveled_m = ...
    distanceTraveled_m;

trajectory.initialPosition_m = ...
    initialPosition;

trajectory.finalPosition_m = ...
    position_m(end,:);

trajectory.realizationId = ...
    getOptionalField(trajCfg, 'realizationId', NaN);

trajectory.randomSeed = ...
    getOptionalField(trajCfg, 'randomSeed', NaN);

trajectory.type = ...
    'constant_velocity_straight_line';
if hasProfile
    trajectory.type = 'piecewise_linear_speed_straight_line';
end

%% ========================================================================
% 10. NUMERICAL VALIDATION
% ==========================================================================

% Position should be finite.

if any(~isfinite(position_m(:)))

    error('Generated trajectory contains non-finite positions.');

end

% Velocity magnitude should equal configured speed.

speedError = ...
    max(abs(speed_mps - speed));

if ~hasProfile && speedError > 1e-10

    error( ...
        'Generated velocity does not match configured speed.');

end

% Check numerical displacement.

expectedDisplacement = ...
    speed * duration;
if hasProfile
    expectedDisplacement = distanceTraveled_m(end);
end

actualDisplacement = ...
    norm(position_m(end,:) - position_m(1,:));

if abs(actualDisplacement - expectedDisplacement) ...
        > max(1e-8, 1e-8 * max(1, expectedDisplacement))

    error( ...
        'Trajectory displacement consistency check failed.');

end

end


%% ========================================================================
% LOCAL FUNCTION
% ==========================================================================

function value = getOptionalField(s, fieldName, defaultValue)

if isfield(s, fieldName)
    value = s.(fieldName);
else
    value = defaultValue;
end

end