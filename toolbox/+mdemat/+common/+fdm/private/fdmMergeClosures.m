function extension=fdmMergeClosures(x,closures,maxBytes)
%FDMMERGECLOSURES Merge faces once; retain exactly one real identity block.
if isempty(closures),extension=[];return;end
if isstruct(closures),closures=num2cell(closures);end
if ~iscell(closures)||numel(closures)>2
    error('mdemat:fdm:InvalidClosure','axisClosures entries contain one or two explicit ghost closure records.');
end
n=numel(x);nodes=x;E=speye(n);B=sparse(n,numel(closures));sides=strings(1,numel(closures));
for face=1:numel(closures)
    c=closures{face};
    if ~isstruct(c)||~isscalar(c)||~all(isfield(c,{'Version','Eext','Bext','PhysicalRowIds', ...
            'GhostRowIds','SourceNodes','BoundaryOrdering'}))||c.Version~=1 || ...
            ~isequal(c.SourceNodes(c.PhysicalRowIds),x)||size(c.Eext,2)~=n || ...
            size(c.Bext,2)~=1||size(c.Bext,1)~=numel(c.SourceNodes)|| ...
            ~allfinite(c.Eext)||~allfinite(c.Bext)|| ...
            ~isequal(c.Eext(c.PhysicalRowIds,:),speye(n))||nnz(c.Bext(c.PhysicalRowIds,:))~=0
        error('mdemat:fdm:InvalidClosure','Closure does not extend the specified physical samples.');
    end
    sides(face)=string(c.BoundaryOrdering);
    if ~ismember(sides(face),["lower","upper"])
        error('mdemat:fdm:InvalidClosure','Closure side is not lower/upper.');
    end
    g=c.GhostRowIds(:);fdmBudget(24*(nnz(E)+nnz(c.Eext(g,:))+numel(x)),maxBytes);
    nodes=[nodes;c.SourceNodes(g)];E=[E;c.Eext(g,:)]; %#ok<AGROW>
    faceB=sparse(numel(g),numel(closures));faceB(:,face)=c.Bext(g,:);B=[B;faceB]; %#ok<AGROW>
end
if numel(unique(sides))~=numel(sides)
    error('mdemat:fdm:InvalidClosure','Each side may have at most one closure.');
end
[nodes,permutation]=sort(nodes);
if any(diff(nodes)<=0),error('mdemat:fdm:InvalidClosure','Merged ghost sources overlap.');end
extension=struct('Eext',E(permutation,:),'Bext',B(permutation,:), ...
    'SourceNodes',nodes,'BoundaryOrdering',sides);
end
