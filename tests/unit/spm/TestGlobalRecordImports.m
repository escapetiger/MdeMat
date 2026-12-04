classdef TestGlobalRecordImports < matlab.unittest.TestCase
    % Wire tags are numeric definitions, never saved constructors.
    methods (Test)
        function everyOldCommonElementCanImportItsGlobalAlgebraicExpansion(test)
            element=mdemat.common.fem.orthotopeExpansion(1, 2);
            tags={'element.base','element.l2','element.h1','element.broken', ...
                'element.l2-orthotope','element.broken-orthotope'};
            C=[1+0.2i;2;-0.3i]; points=[-0.4,0,0.2];
            expected=C.'*element.Basis.eval(points);
            for k=1:numel(tags)
                old=oldElement(element,tags{k});
                record=descriptor('space.spectral',struct('element',old));
                globalSpace=mdemat.custom.execution.State.restoreRepresentation(record);
                test.verifyClass(globalSpace,'mdemat.common.spm.SpectralSpace');
                test.verifyFalse(isprop(globalSpace,'Element'));
                test.verifyEqual(globalSpace.eval(points,C),expected,AbsTol=2e-15);
                moments=element.Mass*C;
                test.verifyEqual(globalSpace.solveMoments(moments),C,AbsTol=2e-14);
                test.verifyEqual(mdemat.custom.execution.State.restoreRepresentation( ...
                    mdemat.custom.execution.State.describeRepresentation(globalSpace)).eval(points,C),expected,AbsTol=2e-15);
                if strcmp(tags{k},'element.base')
                    test.verifyEqual(globalSpace.NPoints,0);
                    test.verifyError(@() globalSpace.projectSamples(ones(3,1)),'mdemat:spm:MissingProjection');
                end
            end
        end
        function oldNodalGlobalExpansionDoesNotBecomeNativeAngularData(test)
            element=mdemat.common.fem.orthotopeExpansion(1, 2, representation="nodal");
            record=descriptor('space.spectral',struct('element',oldElement(element,'element.broken-orthotope')));
            globalSpace=mdemat.custom.execution.State.restoreRepresentation(record);
            C=[1;2i;3]; nodes=globalSpace.Projection.Nodes;
            samples=globalSpace.eval(nodes,C).';
            test.verifyClass(globalSpace,'mdemat.common.spm.SpectralSpace');
            test.verifyEqual(globalSpace.projectSamples(samples),C,AbsTol=3e-14);
        end
        function oldAffineAndScaledRecordsRetainTheirPhysicalSampleDirections(test)
            element=mdemat.common.fem.orthotopeExpansion(1, 2);
            old=oldElement(element,'element.broken-orthotope'); C=[1;0.2i;-0.3];
            points=[-0.4,0,0.2]; direction=[0.1,0.3,-0.2];
            for scaled=[false,true]
                if scaled
                    scales=[2;-3i;0.7;0.5];
                    record=descriptor('space.scaled',struct('element',old,'scales',scales));
                else
                    scales=ones(4,1); record=descriptor('space.affine',struct('element',old));
                end
                restored=mdemat.custom.execution.State.restoreRepresentation(record);
                expected=(scales(1:3).*C).'*element.Basis.eval(points)+scales(4)*direction;
                test.verifyEqual(restored.eval(points,C,direction),expected,AbsTol=3e-15);
                test.verifyEqual(restored.direction(expected,points,C),direction,AbsTol=3e-15);
            end
        end
        function standaloneNativeAndCharacteristicEnvelopeUseTheirCustomOwners(test)
            native=mdemat.custom.kinetic.angularSamples(1,3,reduction='symmetry');
            data=struct('geometry',mdemat.custom.execution.State.describeRepresentation(native.Domain), ...
                'approximator',legacyCoefficients(native), ...
                'volume',mdemat.custom.execution.State.describeRepresentation(native.Projection),'reduction','symmetry');
            old=descriptor('element.l2-sphere',data);
            restored=mdemat.custom.execution.State.restoreRepresentation(old);
            test.verifyClass(restored,'mdemat.custom.kinetic.AngularSampleSpace');
            test.verifyEqual(restored.Projection.Values,native.Projection.Values);
            element=mdemat.custom.sldg.CharacteristicElement(mdemat.common.fem.orthotopeExpansion(1, 1));
            old=descriptor('space.spectral',struct('element',mdemat.custom.sldg.describeElement(element)));
            globalSpace=mdemat.custom.execution.State.restoreRepresentation(old);
            C=[1;2]; points=[-0.3,0.1];
            test.verifyClass(globalSpace,'mdemat.common.spm.SpectralSpace');
            test.verifyEqual(globalSpace.eval(points,C),element.eval(points,C));
            test.verifyError(@() mdemat.common.spm.restoreSpace(old),'mdemat:persistence:UnsupportedTag');
        end
        function discardedLocalTraceDefinitionsAreStillValidated(test)
            element=mdemat.common.fem.orthotopeExpansion(1, 1);
            old=oldElement(element,'element.broken');
            old.data.flux{1}.data.extra=1;
            record=descriptor('space.spectral',struct('element',old));
            test.verifyError(@() mdemat.custom.execution.State.restoreRepresentation(record),'mdemat:persistence:InvalidDescriptor');
        end
    end
end
function value=oldElement(element,tag)
data=struct('geometry',mdemat.custom.execution.State.describeRepresentation(element.Geometry), ...
    'approximator',legacyCoefficients(element));
if ~strcmp(tag,'element.base'), data.volume=mdemat.custom.execution.State.describeRepresentation(element.Volume); end
if ismember(tag,{'element.broken','element.broken-orthotope'})
    data.flux=arrayfun(@mdemat.custom.execution.State.describeRepresentation,element.Flux,UniformOutput=false);
    data.flux=reshape(data.flux,1,[]);
end
value=descriptor(tag,data);
end
function value=descriptor(tag,data), value=struct('schemaVersion',1,'type',tag,'data',data); end

function description=legacyCoefficients(owner)
% Construct a schema-1 value record without instantiating stored class names.
data=struct('basis',mdemat.data.function.describeRepresentation(owner.Basis), ...
    'mass',owner.Mass,'design',owner.Design);
description=struct('schemaVersion',1,'type',['approximation.',owner.RepresentationType],'data',data);
end
