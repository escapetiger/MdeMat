function [p11,p12,p21]=recipePenalty(type,side,ratio,boundary)
% Exact AdjointAssembly penalty coefficients, without geometry.
b12=bias(type{1,2});b21=bias(type{2,1});p12=side*b12;p21=side*b21;
if boundary
    switch string(type{1,1})
        case {"boundary","all","boundaryw","allw"}
            switch string(type{1,2})
                case "central",beta=.5;
                case "right",beta=double(side>0);
                case "left",beta=double(side<0);
                otherwise,beta=0;
            end
            if ismember(string(type{1,1}),["boundaryw","allw"]),beta=beta*ratio;end
        otherwise,beta=0;
    end
else
    switch string(type{1,1})
        case "all",beta=1;
        case "allw",beta=ratio;
        otherwise,beta=0;
    end
end
p11=side*beta;
end
function b=bias(kind)
switch string(kind),case "right",b=.5;case "left",b=-.5;otherwise,b=0;end
end
