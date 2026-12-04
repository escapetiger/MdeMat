function pages=cellCoefficientPages(value,componentShape,nCells,cells)
%CELLCOEFFICIENTPAGES Validate constant or global-cell coefficient arrays.
% Numeric entries have COMPONENTSHAPE followed by either one constant page
% or nCells pages in global cell order. CELLS preserves selected/repeated
% cell order; selected-only coefficient pages are deliberately ambiguous.
if nargin<4, cells=1:nCells; end
n=prod(componentShape);
if ~isnumeric(value)||any(~isfinite(value(:)))||~ismember(numel(value),[n,n*nCells])
    error('mdemat:dg:CoefficientPages','Supply one constant page or one coefficient page per global cell.');
end
if ~isnumeric(cells)||any(~isfinite(cells))||any(cells~=fix(cells))||any(cells<1|cells>nCells)
    error('mdemat:dg:CoefficientCells','Coefficient cell selection is invalid.');
end
pages=reshape(value,n,[]);
if size(pages,2)>1, pages=pages(:,cells); end
pages=reshape(pages,[componentShape,numel(pages)/n]);
end
