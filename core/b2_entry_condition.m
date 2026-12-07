function cond = b2_entry_condition(cfg, Mp, Mn, servingQuantity, neighbourQuantity)
% B2_ENTRY_CONDITION Event B2 entering condition, TS 38.331 §5.5.4.9.
% Entering:
%   Mp + Hys < Thresh1
%   Mn + Ofn + Ocn - Hys > Thresh2
%
% Mp and Mn must already be selected L3-filtered measurements in the
% configured quantities. For the Version 4 baseline use
% b2_entry_condition(cfg, filtered) so the selector chooses RSRP correctly.
% Numeric legacy calls remain supported only for compatibility; callers
% should migrate to the structured interface or pass both quantity names.

b2 = cfg.mobility.b2;
if nargin == 2 && isstruct(Mp)
    [Mp, Mn, servingQuantity, neighbourQuantity] = b2_select_measurements(cfg, Mp);
elseif nargin < 5
    % Compatibility path for historical experiment drivers. This uses the
    % legacy shared triggerQuantity field and is not the V4 baseline API.
    if nargin < 4 || isempty(servingQuantity)
        if isfield(b2,'triggerQuantity')
            servingQuantity = b2.triggerQuantity;
        else
            servingQuantity = b2.servingTriggerQuantity;
        end
    end
    if nargin < 5 || isempty(neighbourQuantity)
        if isfield(b2,'triggerQuantity')
            neighbourQuantity = b2.triggerQuantity;
        else
            neighbourQuantity = b2.neighbourTriggerQuantity;
        end
    end
end

[th1, unit1] = thresholdFor(b2, servingQuantity, true);
[th2, unit2] = thresholdFor(b2, neighbourQuantity, false);
if ~strcmp(unit1,unitFor(servingQuantity)) || ~strcmp(unit2,unitFor(neighbourQuantity))
    error('b2_entry_condition:units','Configured B2 threshold units do not match trigger quantities.');
end
if ~isscalar(th1) || ~isfinite(th1) || ~isscalar(th2) || ~isfinite(th2)
    error('b2_entry_condition:thresholds','B2 thresholds must be finite calibrated values for both configured quantities.');
end
if ~isnumeric(Mp) || ~isnumeric(Mn) || ~isreal(Mp) || ~isreal(Mn)
    error('b2_entry_condition:inputs','B2 measurements must be real numeric arrays.');
end
if ~isequal(size(Mp),size(Mn)) && ~(isvector(Mp) && isvector(Mn) && numel(Mp)==numel(Mn))
    error('b2_entry_condition:shape','Serving and neighbour measurements must have matching shapes.');
end
if any(~isfinite(Mp(:))) || any(~isfinite(Mn(:)))
    error('b2_entry_condition:finite','B2 measurements must be finite.');
end
cond = (Mp + b2.hysteresis_dB < th1) & ...
       (Mn + b2.offsetFrequency_dB + b2.offsetCell_dB - b2.hysteresis_dB > th2);
end

function [th, unit] = thresholdFor(b2, quantity, serving)
q = upper(char(quantity));
switch q
    case 'RSRP'
        unit = 'dBm';
        if serving, field='threshold1_dBm'; else, field='threshold2_dBm'; end
    case {'SINR','RS-SINR'}
        unit = 'dB';
        if serving, field='sinrThreshold1_dB'; else, field='sinrThreshold2_dB'; end
    case 'RSRQ'
        unit = 'dB';
        if serving, field='rsrqThreshold1_dB'; else, field='rsrqThreshold2_dB'; end
    otherwise
        error('b2_entry_condition:quantity','Unsupported B2 quantity: %s.',q);
end
if ~isfield(b2,field), th=NaN; else, th=b2.(field); end
end

function unit = unitFor(quantity)
if strcmpi(quantity,'RSRP'), unit='dBm'; else, unit='dB'; end
end
