function [U,S,V]=rangeBalancedFactors(U,S,V)
% Move only range-safe binary column scales into the core. Two fixed sweeps
% let a small opposite factor free headroom before a large one is moved.
% No nonzero real/imaginary component may disappear in this preparation.
for sweep=1:2
    [U,S]=moveColumns(U,S);
    [V,transposed]=moveColumns(V,S.');
    S=transposed.';
end
end

function [factor,core]=moveColumns(factor,core)
for column=1:size(factor,2)
    original=factor(:,column);
    largest=full(max(max(abs(real(original)),abs(imag(original)))));
    if isempty(largest) || largest==0,continue;end
    [~,exponent]=log2(largest);
    scale=pow2(exponent-1);
    if scale==1,continue;end
    candidate=original/scale;
    candidateCore=core(column,:)*scale;
    if preservesRange(original,candidate) && preservesRange(core(column,:),candidateCore)
        factor(:,column)=candidate;core(column,:)=candidateCore;
    end
end
end

function valid=preservesRange(original,candidate)
valid=all(isfinite(candidate),'all') && ...
    ~any(real(original)~=0 & real(candidate)==0,'all') && ...
    ~any(imag(original)~=0 & imag(candidate)==0,'all');
end
