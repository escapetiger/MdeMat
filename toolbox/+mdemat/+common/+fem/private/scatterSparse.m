function matrix=scatterSparse(rows,columns,values,nrows,ncolumns)
%SCATTERSPARSE Coalesce separate physical incidence/value arrays.
% Keep real indices separate from complex or single values. A mixed COO
% table needlessly copies indices and can round them to the value precision.
arguments
    rows {mustBeNumeric}
    columns {mustBeNumeric}
    values {mustBeNumeric}
    nrows (1,1) {mustBeNumeric,mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
    ncolumns (1,1) {mustBeNumeric,mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
end
if numel(rows)~=numel(columns)||numel(rows)~=numel(values)||nrows>flintmax||ncolumns>flintmax
    error('mdemat:linalg:TripletShape','COO arrays must have matching lengths and exact matrix dimensions.');
end
if any(imag(rows)~=0,'all')||any(imag(columns)~=0,'all')
    error('mdemat:linalg:TripletIndices','COO indices must be real.');
end
rows=real(rows(:));columns=real(columns(:));
if any(~isfinite(rows)|rows<1|rows~=fix(rows)|rows>nrows)|| ...
        any(~isfinite(columns)|columns<1|columns~=fix(columns)|columns>ncolumns)
    error('mdemat:linalg:TripletIndices','COO indices must reference the prescribed matrix shape.');
end
if any(~isfinite(values),'all')
    error('mdemat:linalg:TripletValues','COO values must be finite.');
end
matrix=sparse(double(rows),double(columns),double(values(:)),double(nrows),double(ncolumns));
end
