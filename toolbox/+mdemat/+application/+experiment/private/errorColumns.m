function selected=errorColumns(names,metadata)
%ERRORCOLUMNS Recognize declared numerical-error column conventions.
% Names identify retained measurements, not a claim of error certification.
names=lower(string(names));selected=false(size(names));
for k=1:numel(names)
    key=names(k);
    selected(k)=any(key==["l1","l2","linf","max_error"])|| ...
        endsWith(key,"error")||endsWith(key,"errornorm")||endsWith(key,"residualnorm");
end
% Some research tables use field names such as D_all, Q or Psi for explicitly
% defined interlevel differences. Their producer declares the mathematical
% meaning; a variable name or its numerical size cannot establish it.
if nargin>=2&&isstruct(metadata)&&isscalar(metadata)&&isfield(metadata,'ErrorColumns')
    declared=metadata.ErrorColumns;
    if ischar(declared)||isstring(declared)||iscellstr(declared)
        selected=selected|ismember(names,lower(string(declared)));
    end
end
end
