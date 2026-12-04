function block=localLoadBlock(test,values,options)
%LOCALLOADBLOCK Bind nl-by-cells-by-fields loads to a physical-dual space.
arguments
    test
    values {mustBeNumeric}
    options.testElements {mustBeInteger} = (1:test.NMeshElements).'
    options.testDofs {mustBeInteger} = (1:test.NLocalDofs).'
end
block=struct('Values',values,'BasisConvention',"physicalDual", ...
    'TestSpaceId',test.Identity,'TestElements',options.testElements(:), ...
    'TestDofs',options.testDofs(:));
end
