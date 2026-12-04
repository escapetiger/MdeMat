function values=previewReferenceValues(reference,coordinates,time)
%PREVIEWREFERENCEVALUES Evaluate a producer-owned spatial reference.
% Physical coordinates are d-by-n. The returned rows retain their declared
% physical components; selection belongs to the requesting observer. This
% function is called only inside the producer's active execution scope.
arguments
    reference
    coordinates {mustBeNumeric,mustBeReal,mustBeFinite}
    time = []
end
if isa(reference,'function_handle')
    arity=nargin(reference);
    if isempty(time)||arity==1
        values=reference(coordinates);
    elseif arity==2
        values=reference(coordinates,time);
    else
        values=reference(coordinates,t=time);
    end
else
    assert(isnumeric(reference)&&isvector(reference), ...
        'mdemat:execution:ReferenceValues','A spatial reference is a numeric constant or producer-owned callback.');
    values=repmat(reference(:),1,size(coordinates,2));
end
count=size(coordinates,2);
assert(isnumeric(values)&&all(isfinite(values),'all'), ...
    'mdemat:execution:ReferenceValues','A physical reference must return finite numerical samples.');
if isscalar(values)
    values=repmat(values,1,count);
elseif isvector(values)&&numel(values)==count
    values=reshape(values,1,[]);
elseif ismatrix(values)&&size(values,2)~=count&&size(values,1)==count
    values=values.';
end
assert(ismatrix(values)&&size(values,2)==count, ...
    'mdemat:execution:ReferenceValues','Reference values require physical-component rows and one column per coordinate.');
end
