function [Mp, Mn, servingQuantity, neighbourQuantity] = b2_select_measurements(cfg, filtered)
% B2_SELECT_MEASUREMENTS Select L3-filtered measurements for Event B2.
% Version 4 primary configuration supports independently selected NR and
% E-UTRA trigger quantities. The configured quantities must match the
% measurement fields and their units.

if ~isstruct(cfg) || ~isfield(cfg,'mobility') || ~isfield(cfg.mobility,'b2')
    error('b2_select_measurements:config','cfg.mobility.b2 is required.');
end
if ~isstruct(filtered) || ~isfield(filtered,'nr') || ~isfield(filtered,'lte')
    error('b2_select_measurements:measurements','filtered.nr and filtered.lte are required.');
end
b2 = cfg.mobility.b2;
if isfield(b2,'servingTriggerQuantity')
    servingQuantity = upper(char(b2.servingTriggerQuantity));
else
    servingQuantity = upper(char(b2.triggerQuantity)); % legacy compatibility
end
if isfield(b2,'neighbourTriggerQuantity')
    neighbourQuantity = upper(char(b2.neighbourTriggerQuantity));
else
    neighbourQuantity = upper(char(b2.triggerQuantity)); % legacy compatibility
end
Mp = selectOne(filtered.nr, servingQuantity, 'NR serving');
Mn = selectOne(filtered.lte, neighbourQuantity, 'E-UTRA neighbour');
if numel(Mp) ~= numel(Mn)
    error('b2_select_measurements:alignment','NR and E-UTRA B2 streams must have equal length.');
end
end

function x = selectOne(rat, quantity, label)
switch quantity
    case 'RSRP'
        field = 'rsrp_dBm';
    case {'SINR','RS-SINR'}
        field = 'sinr_dB';
    case 'RSRQ'
        field = 'rsrq_dB';
    otherwise
        error('b2_select_measurements:quantity','Unsupported %s trigger quantity: %s.',label,quantity);
end
if ~isfield(rat,field)
    error('b2_select_measurements:missingField','Missing %s measurement field %s.',label,field);
end
x = rat.(field);
if ~isnumeric(x) || ~isreal(x) || any(~isfinite(x(:)))
    error('b2_select_measurements:invalidData','%s %s measurements must be finite real numeric values.',label,quantity);
end
x = x(:);
end
