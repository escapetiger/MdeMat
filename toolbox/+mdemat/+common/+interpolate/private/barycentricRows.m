function rows = barycentricRows(nodes,weights,queries)
%BARYCENTRICROWS Stable second-form Lagrange rows for one bounded query block.
n=numel(nodes); q=numel(queries);
rows=zeros(q,n,'like',nodes);
if q==0, return; end
differences=queries-nodes.';
[hitRows,hitColumns]=find(differences==0);
if ~isempty(hitRows)
    rows(sub2ind([q,n],hitRows,hitColumns))=1;
end
active=true(q,1); active(hitRows)=false;
if ~any(active), return; end
d=differences(active,:);
overflow=any(~isfinite(d),2);
if any(overflow)
    values=queries(active); values=values(overflow);
    scale=max(max(abs(nodes)),abs(values));
    d(overflow,:)=values./scale-nodes.'./scale;
end
nearest=min(abs(d),[],2);
terms=(nearest./d).*weights.';
rowScale=max(abs(terms),[],2);
if any(rowScale==0 | ~isfinite(rowScale))
    error('mdemat:interpolate:IllConditionedEvaluation','The barycentric terms are not numerically resolvable.');
end
terms=terms./rowScale;
% Compensated accumulation reduces avoidable denominator cancellation.
denominator=zeros(size(terms,1),1,'like',nodes); correction=denominator;
for i=1:n
    value=terms(:,i)-correction;
    next=denominator+value;
    correction=(next-denominator)-value;
    denominator=next;
end
if any(denominator==0 | ~isfinite(denominator))
    error('mdemat:interpolate:IllConditionedEvaluation','The interpolation denominator is numerically singular.');
end
rows(active,:)=terms./denominator;
if any(~isfinite(rows),'all')
    error('mdemat:interpolate:IllConditionedEvaluation','Interpolation rows exceed the representable range.');
end
end
