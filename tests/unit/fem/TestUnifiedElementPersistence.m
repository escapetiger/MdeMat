classdef TestUnifiedElementPersistence < matlab.unittest.TestCase
    methods (Test)
        function recipesAndCanonicalNumberingRoundtripByValue(test)
            elements={mdemat.common.fem.lagrangeElement("triangle",4), ...
                mdemat.common.fem.modalElement("hexahedron",2), ...
                mdemat.common.fem.crouzeixRaviartElement("tetrahedron"), ...
                mdemat.common.fem.hermiteElement("interval"), ...
                mdemat.common.fem.bognerFoxSchmitElement(), ...
                mdemat.common.fem.morleyElement(),mdemat.common.fem.bellElement(), ...
                mdemat.common.fem.argyrisElement("triangle",5,dual="normal-mean"), ...
                mdemat.common.fem.raviartThomasElement("tetrahedron",1), ...
                mdemat.common.fem.brezziDouglasMariniElement("triangle",2), ...
                mdemat.common.fem.nedelecFirstElement("hexahedron",1), ...
                mdemat.common.fem.nedelecSecondElement("tetrahedron",2)};
            for k=1:numel(elements)
                original=mdemat.common.fem.Space(meshFor(elements{k}.CellType),elements{k});
                record=mdemat.custom.execution.State.describeRepresentation(original);
                restored=mdemat.custom.execution.State.restoreRepresentation(record);
                test.verifyClass(restored.Element,class(original.Element));
                test.verifyEqual(restored.Element.Recipe,original.Element.Recipe);
                test.verifyEqual(restored.Conformity,original.Conformity);
                test.verifyEqual(restored.DofMap,original.DofMap);
                [xi,~]=mdemat.common.fem.referenceRule(elements{k}.CellType,2);
                a=mdemat.common.fem.cellTabulation(original,xi);b=mdemat.common.fem.cellTabulation(restored,xi);
                test.verifyEqual(b.Values,a.Values,AbsTol=3e-12);
                test.verifyEqual(b.Gradients,a.Gradients,AbsTol=3e-11);
                test.verifyEqual(b.Hessians,a.Hessians,AbsTol=3e-10);
            end
            e=mdemat.common.fem.lagrangeElement("triangle",2);
            dg=mdemat.common.fem.Space(meshFor("triangle"),e,conformity="L2");
            copy=mdemat.common.fem.restoreSpace(mdemat.custom.execution.State.describeRepresentation(dg));
            test.verifyEqual(copy.Conformity,"L2");test.verifyEqual(copy.NGlobalDofs,2*e.NDofs);
        end

        function historicalLocalTagsRestoreOnlyConcreteElements(test)
            e=mdemat.common.fem.orthotopeExpansion(1,2);leaf=@mdemat.custom.execution.State.describeRepresentation;
            for tag={'element.base','element.l2','element.h1','element.broken','element.l2-orthotope','element.broken-orthotope'}
                data=struct('geometry',leaf(e.Geometry),'approximator',legacyCoefficients(e));
                if ~strcmp(tag{1},'element.base'),data.volume=leaf(e.Volume);end
                if contains(tag{1},'broken')
                    data.flux=arrayfun(leaf,e.Flux,UniformOutput=false);data.flux=reshape(data.flux,1,[]);
                end
                restored=mdemat.common.fem.restoreSpace(struct('schemaVersion',1,'type',tag{1},'data',data));
                test.verifyClass(restored,'mdemat.common.fem.Element');
                test.verifyEqual(restored.eval([-0.3,0.2],[1;2i;-0.4]),e.eval([-0.3,0.2],[1;2i;-0.4]),AbsTol=2e-14);
            end
        end

        function characteristicContextOwnsClippingAndPreservesReferenceMass(test)
            reference=mdemat.common.fem.orthotopeExpansion(1,2,representation="nodal");
            context=mdemat.custom.sldg.CharacteristicElement(reference);
            context.clipVolume(0.7,-0.13,1/3);
            record=mdemat.custom.sldg.describeElement(context);copy=mdemat.custom.sldg.restoreElement(record);
            test.verifyFalse(isa(context,'mdemat.common.fem.Element'));
            test.verifyEqual(copy.NVolumePieces,0);test.verifyEqual(copy.ReferenceElement.Volume.Values,reference.Volume.Values);
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3),reference);
            first=mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
            second=mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
            test.verifyFalse(first.CharacteristicElement==second.CharacteristicElement);
            B=first.assembleMatrix(0.7,0.2,0.2);
            test.verifyEqual(full(B),full(kron(speye(3),reference.Mass)),AbsTol=3e-14);
            test.verifyClass(space.Element,class(reference));
        end

        function corruptedRecipesAndNumberingAreRejected(test)
            space=mdemat.common.fem.Space(meshFor("triangle"),mdemat.common.fem.bellElement());
            record=mdemat.custom.execution.State.describeRepresentation(space);wrong=record;
            wrong.data.dofMap.NGlobalDofs=wrong.data.dofMap.NGlobalDofs+1;
            test.verifyError(@()mdemat.common.fem.restoreSpace(wrong),'mdemat:persistence:InvalidDescriptor');
            wrong=record;wrong.data.element.data.recipe.Exponents(1,1)=-1;
            test.verifyError(@()mdemat.common.fem.restoreSpace(wrong),'mdemat:persistence:InvalidDescriptor');
            wrong=record;wrong.data.element.data.recipe.Coefficients=@sin;
            test.verifyError(@()mdemat.common.fem.restoreSpace(wrong),'mdemat:persistence:InvalidDescriptor');
            wrong=record;wrong.data.element.data.recipe.constructor='arbitrary';
            test.verifyError(@()mdemat.common.fem.restoreSpace(wrong),'mdemat:persistence:InvalidDescriptor');
        end
    end
end

function mesh=meshFor(type)
switch type
    case "interval",mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
    case "quadrilateral",mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,1]);
    case "hexahedron",mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1,0,1],[1,1,1]);
    case "triangle",mesh=mdemat.data.mesh.Triangulation([0,0;1,0;0.2,1;1.3,1.1],[1,2,3;2,4,3]);
    case "tetrahedron",mesh=mdemat.data.mesh.Triangulation([0,0,0;1,0,0;0,1,0;0,0,1],[1,2,3,4]);
end
end

function description=legacyCoefficients(owner)
data=struct('basis',mdemat.data.function.describeRepresentation(owner.Basis),'mass',owner.Mass,'design',owner.Design);
description=struct('schemaVersion',1,'type',['approximation.',owner.RepresentationType],'data',data);
end
