function yes=matchingReferenceTime(a,b)
%MATCHINGREFERENCETIME A time-tagged reference belongs to one physical time.
% Zero is exact; a tiny clock cannot borrow an absolute tolerance from one.
yes=isempty(a)&&isempty(b);
if isnumeric(a)&&isreal(a)&&isscalar(a)&&isfinite(a)&& ...
        isnumeric(b)&&isreal(b)&&isscalar(b)&&isfinite(b)
    if a==0||b==0
        yes=a==b;
    else
        yes=abs(a-b)<=32*eps(max([abs(a),abs(b)]));
    end
end
end
