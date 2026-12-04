function counts=samplingResolution(degree)
%SAMPLINGRESOLUTION Default closed-cell display nodes per reference direction.
%   This is a preview resolution, independent of error/integration rules. A
%   degree-p field uses max(4,p+2) nodes (simplex: subdivisions). Explicit
%   user display counts remain authoritative. Vector degrees stay per-axis.
arguments
    degree double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
end
counts=max(4,degree+2);
end
