function Y=evaluateCurl(space,c,xi,options)
%EVALUATECURL Reconstruct physical curl; component axes precede nq, ne, nFields.
arguments
    space
    c
    xi double {mustBeReal,mustBeFinite}
    options.elements (1,:) double = 1:space.NMeshElements
    options.coordinateSystem (1,1) string {mustBeMember(options.coordinateSystem,["reference","physical"])} = "reference"
    options.outside (1,1) string {mustBeMember(options.outside,["error","nan"])} = "error"
    options.valueLayout (1,1) string {mustBeMember(options.valueLayout,["componentsFirst","scalar"])} = "componentsFirst"
end
Y=mdemat.common.fem.internal.evaluate("curl",space,c,xi,options);
end
