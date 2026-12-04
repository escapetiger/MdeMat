function core=balancedCore(left,middle,right)
% Prefer a representable intermediate product and try the other association
% on nonfinite output. This is a bounded range policy, not arbitrary-gauge
% arithmetic or a certificate for multiplication/orthogonalization roundoff.
leftEstimate=logMaximum(left)+logMaximum(middle)+log(max(1,size(left,2)));
rightEstimate=logMaximum(middle)+logMaximum(right)+log(max(1,size(middle,2)));
limits=[log(realmin),log(realmax)];
leftRisk=max([limits(1)-leftEstimate,leftEstimate-limits(2),0]);
rightRisk=max([limits(1)-rightEstimate,rightEstimate-limits(2),0]);
leftFirst=leftRisk<rightRisk || leftRisk==rightRisk && leftEstimate<=rightEstimate;
if leftFirst,core=(left*middle)*right;
else,core=left*(middle*right);end
if any(~isfinite(core),'all')
    if leftFirst,core=left*(middle*right);
    else,core=(left*middle)*right;end
end
if any(~isfinite(core),'all')
    error('mdemat:lowrank:UnrepresentableCore', ...
        'Neither small-core association has a finite representation at this factor gauge.');
end
end

function value=logMaximum(matrix)
largest=full(max(max(max(abs(real(matrix)),abs(imag(matrix))))));
if isempty(largest) || largest==0,value=-Inf;else,value=log(largest);end
end
