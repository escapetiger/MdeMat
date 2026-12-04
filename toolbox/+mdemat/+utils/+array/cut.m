function S = cut(T, d)
%CUT Slice one axis and apply MATLAB squeeze to each numeric slice.
%   slices=cut(T,d) returns a column cell array in increasing index order
%   along d. Each cell contains squeeze of the corresponding slice in the
%   original axis order. Other singleton axes are removed according to
%   MATLAB squeeze, including its two-dimensional row/column convention.
%   This shape contract removes singleton axes through squeeze. Any empty T returns the empty cell {}.

validateattributes(d,{'numeric'},{'real','finite','scalar','integer','positive','<=',ndims(T)});
if isempty(T)
    S = {};
    return;
end
p = [d, setdiff(1:ndims(T), d)];
T = permute(T, p);
S = num2cell(T, 2:ndims(T));
S = cellfun(@(s) squeeze(ipermute(s, p)), S, 'Un', 0);
end