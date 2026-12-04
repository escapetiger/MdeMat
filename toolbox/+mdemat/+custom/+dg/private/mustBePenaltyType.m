function mustBePenaltyType(value)
%MUSTBEPENALTYTYPE Validate the four declared adjoint penalty slots.
assert(iscell(value) && isequal(size(value),[2,2]), ...
    'mdemat:fem:PenaltyType', 'Penalty types require a 2-by-2 cell array.');
allowed = {{'boundary','boundaryw','all','allw'}, {'central','right','left'}; ...
    {'central','right','left'}, {}};
for index = 1:4
    item = value{index};
    text = ischar(item) && (isrow(item)||isempty(item)) || ...
        isstring(item) && isscalar(item) && ~ismissing(item);
    assert(text && (strlength(string(item))==0 || any(strcmp(item,allowed{index}))), ...
        'mdemat:fem:PenaltyType', 'Unsupported penalty type in slot %d.', index);
end
end
