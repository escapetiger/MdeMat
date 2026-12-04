function description=describeElement(element)
%DESCRIBEELEMENT Persist the reference definition, omitting all clipping state.
arguments
    element (1,1) mdemat.custom.sldg.CharacteristicElement
end
data=struct('referenceElement',mdemat.common.fem.describeSpace(element.ReferenceElement));
description=struct('schemaVersion',2,'type','element.sl-orthotope','data',data);
end
