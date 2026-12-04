classdef TestFiniteElementMethodStages < matlab.unittest.TestCase
    methods (Test)
        function constructorAndPublicViewsCannotMutateOwnedQuadrature(test)
            geometry=mdemat.data.geometry.Orthotope([-.5,.5]);
            basis=mdemat.data.function.CompiledOrthogonalBasis(1,'monic_unit_legendre');
            external=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(1));
            external.setPoints(geometry,2);test.verifyEmpty(external.Values);
            element=mdemat.common.fem.Element(geometry,basis,external,[],mass=1,design=1);
            test.verifyEmpty(external.Values);
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],1),element);
            test.verifyEqual(full(mdemat.common.fem.projectField(space,1)),1,AbsTol=2e-14);
            external.Weights=2*external.Weights;view=element.Volume;view.Weights=3*view.Weights;
            test.verifyEqual(full(mdemat.common.fem.projectField(space,1)),1,AbsTol=2e-14);
            owned=element.volumeData();test.verifyEqual(sum(owned.Weights),1,AbsTol=2e-14);
            element.Mass=2;test.verifyEqual(element.solveMoments(4),2,AbsTol=2e-14);
            element.Mass=4;test.verifyEqual(element.solveMoments(4),1,AbsTol=2e-14);
        end
        function familyFactoriesReturnConcreteMathematicalMethods(test)
            methods={mdemat.common.fem.lagrangeElement("triangle",2),mdemat.common.fem.modalElement("quadrilateral",1), ...
                mdemat.common.fem.crouzeixRaviartElement("triangle"),mdemat.common.fem.hermiteElement("interval"), ...
                mdemat.common.fem.bognerFoxSchmitElement(),mdemat.common.fem.morleyElement(), ...
                mdemat.common.fem.bellElement(),mdemat.common.fem.argyrisElement(), ...
                mdemat.common.fem.raviartThomasElement("triangle",0),mdemat.common.fem.brezziDouglasMariniElement("triangle",1), ...
                mdemat.common.fem.nedelecFirstElement("triangle",0),mdemat.common.fem.nedelecSecondElement("triangle",1)};
            for k=1:numel(methods)
                method=methods{k};test.verifyNotEqual(class(method),'mdemat.common.fem.Element');
                record=mdemat.common.fem.describeSpace(method);restored=mdemat.common.fem.restoreSpace(record);
                test.verifyEqual(class(restored),class(method));test.verifyEqual(restored.Recipe,method.Recipe);
            end
            test.verifyClass(mdemat.common.fem.orthotopeExpansion(2,1),'mdemat.common.fem.element.ModalExpansionElement');
            test.verifyClass(mdemat.common.fem.orthotopeExpansion(2,1,representation="nodal"),'mdemat.common.fem.element.NodalExpansionElement');
        end
        function actualDualStageReachesInterpolationTabulationAndEssentialData(test)
            mesh=mdemat.data.mesh.Grid({[0,.3,1]});base=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            element=ScaledLagrangeProbe(2);space=mdemat.common.fem.Space(mesh,element);
            xi=[-.2,.1];T=mdemat.common.fem.cellTabulation(base,xi);S=mdemat.common.fem.cellTabulation(space,xi);
            test.verifyEqual(S.Values,T.Values/2,AbsTol=4e-14);
            f=@(X)1+X(1,:);coefficients=mdemat.common.fem.interpolateField(space,f);
            original=mdemat.common.fem.interpolateField(base,f);
            test.verifyEqual(coefficients,2*original,AbsTol=3e-14);
            test.verifyEqual(mdemat.common.fem.evaluateField(space,coefficients,xi), ...
                mdemat.common.fem.evaluateField(base,original,xi),AbsTol=5e-14);
            facets=find(space.Topology.Facets.IsBoundary).';
            c=mdemat.common.fem.dirichletConstraints(space,facets,f);
            test.verifyLessThan(norm(c.Matrix*coefficients-c.Values),5e-14);
            test.verifyGreaterThan(element.DofCalls,0);
            test.verifyEqual(full(mdemat.common.fem.assembleMass(space)),full(mdemat.common.fem.assembleMass(base))/4,AbsTol=5e-14);
        end
        function derivedElementRecordsNeverSilentlyFallBackToParent(test)
            actual=ScaledLagrangeProbe(2);record=mdemat.common.fem.describeSpace(actual);
            test.verifyError(@()mdemat.common.fem.restoreSpace(record),'mdemat:persistence:UnsupportedRepresentation');
            trusted=ScaledLagrangeProbe(2);restored=mdemat.common.fem.restoreSpace(record,prototype=trusted);
            test.verifyTrue(restored==trusted);test.verifyClass(restored,'ScaledLagrangeProbe');
            test.verifyError(@()mdemat.common.fem.restoreSpace(record,prototype=ScaledLagrangeProbe(3)), ...
                'mdemat:persistence:PrototypeMismatch');
            for extension=["mat","json"]
                file=string(tempname)+"."+extension;guard=onCleanup(@()delete(file));
                mdemat.utils.io.writeRecord(file,record);saved=mdemat.utils.io.readRecord(file);
                test.verifyTrue(mdemat.common.fem.restoreSpace(saved,prototype=trusted)==trusted);clear guard
            end
        end
        function translatedDerivedDualUsesTheWholeGeometryCacheKey(test)
            mesh=mdemat.data.mesh.Grid({[0,.5,1]});element=PositionScaledLagrangeProbe();
            space=mdemat.common.fem.Space(mesh,element);xi=[-.2,.15];
            table=mdemat.common.fem.cellTabulation(space,xi);
            form=mdemat.common.fem.MassForm(space);A=form.assemble();
            for k=1:2
                geometry=space.cellGeometry(k);scale=1+geometry.Origin(1);
                % Independent closed-form P1 oracle, without another FE kernel.
                values=[.5-xi;.5+xi]/scale;
                test.verifyEqual(reshape(table.Values(:,:,:,k),2,[]),values,AbsTol=3e-14);
                gradient=repmat([-1;1]/(geometry.Jacobian*scale),1,numel(xi));
                test.verifyEqual(reshape(table.Gradients(:,:,:,:,k),2,[]),gradient,AbsTol=3e-14);
                ids=space.dofIndices(k);expected=abs(geometry.Jacobian)/scale^2*[1/3,1/6;1/6,1/3];
                test.verifyEqual(full(A(ids,ids)),expected,AbsTol=3e-14);
            end
            coefficients=mdemat.common.fem.interpolateField(space,1);
            test.verifyEqual(mdemat.common.fem.evaluateField(space,coefficients,xi),ones(1,2,2),AbsTol=3e-14);
            native=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            nativeTable=mdemat.common.fem.cellTabulation(native,xi);
            test.verifyTrue(nativeTable.ConstructionDiagnostics{2}.CacheHit);
        end
        function invalidTransformNeverPoisonsPreviouslyAcceptedGeometry(test)
            element=InvalidElementTransformProbe();space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.7,1]}),element);
            a=mdemat.common.fem.cellTabulation(space,0,elements=1);element.Fail=true;
            test.verifyError(@()mdemat.common.fem.cellTabulation(space,0,elements=2),'mdemat:fem:DualResidual');
            b=mdemat.common.fem.cellTabulation(space,0,elements=1);
            test.verifyEqual(a.Values,b.Values);test.verifyTrue(b.ConstructionDiagnostics{1}.CacheHit);
        end
        function localFormOverrideIsSharedBySparseForwardAndAdjointActions(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.7,1]}),mdemat.common.fem.lagrangeElement("interval",2));
            actual=ScaledMassFormProbe(space,2,coefficient=1+.3i);A=actual.assemble();
            reference=mdemat.common.fem.assembleMass(space,space,coefficient=1+.3i);
            test.verifyEqual(full(A),2*full(reference),AbsTol=5e-14);
            x=reshape(sin(1:2*space.NGlobalDofs),space.NGlobalDofs,2)+.2i;
            test.verifyEqual(actual.apply(x),A*x,AbsTol=8e-14);
            test.verifyEqual(actual.apply(x,action="adjoint"),A'*x,AbsTol=8e-14);
            test.verifyEqual(actual.LocalCalls,3*space.NMeshElements);
            before=actual.LastReport;actual.Fail=true;
            test.verifyError(@()actual.assemble(),'mdemat:test:LocalFormFailure');
            test.verifyEqual(actual.LastReport,before);test.verifyEqual(actual.Status,"FAILED");
            actual.Fail=false;test.verifyEqual(actual.assemble(),A);
        end
        function expansionStagesReachFitOwnedTablesTracesAndPhysicalIntegrals(test)
            base=mdemat.common.fem.orthotopeExpansion(1,1);actual=ScaledModalExpansionProbe(2);
            volume=actual.Volume;test.verifyEqual(volume.Values,2*base.Volume.Values,AbsTol=3e-14);
            test.verifyEqual(volume.Partials{1},2*base.Volume.Partials{1},AbsTol=3e-14);
            flux=actual.Flux;original=base.Flux;
            for k=1:numel(flux),test.verifyEqual(flux(k).Values,2*original(k).Values,AbsTol=3e-14);end
            mesh=mdemat.data.mesh.Grid({[0,.3,1]});a=mdemat.common.fem.Space(mesh,base);b=mdemat.common.fem.Space(mesh,actual);
            f=@(X)1+X(1,:);ca=a.fit(f);cb=b.fit(f);
            test.verifyEqual(cb,ca/2,AbsTol=5e-14);
            test.verifyEqual(b.eval([-.2,.1],cb),a.eval([-.2,.1],ca),AbsTol=5e-14);
            test.verifyEqual(b.integrationWeights(),2*a.integrationWeights(),AbsTol=5e-14);
            test.verifyEqual(b.integrationWeights().'*cb,a.integrationWeights().'*ca,AbsTol=5e-14);
            matrix=mdemat.common.fem.assembleMass(b);test.verifyEqual(full(matrix),4*full(mdemat.common.fem.assembleMass(a)),AbsTol=8e-14);
        end
        function boundaryFormUsesTheSameActualForwardAndAdjointPipeline(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,2]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("quadrilateral",1));
            form=mdemat.common.fem.BoundaryMassForm(space,coefficient=2+.3i);A=form.assemble();
            x=sin((1:space.NGlobalDofs).')+.2i;
            test.verifyEqual(form.apply(x),A*x,AbsTol=5e-14);
            test.verifyEqual(form.apply(x,action="adjoint"),A'*x,AbsTol=5e-14);
            test.verifyEqual(mdemat.common.fem.assembleBoundaryMass(space,coefficient=2+.3i),A);
        end
        function allFormsKeepOriginalAssemblyAndActionEquations(test)
            mesh=mdemat.data.mesh.Grid({[0,.3,1]});space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",2));
            x=sin((1:space.NGlobalDofs).');
            forms={mdemat.common.fem.MassForm(space),mdemat.common.fem.StiffnessForm(space),mdemat.common.fem.HessianForm(space)};
            for k=1:numel(forms),test.verifyEqual(forms{k}.apply(x),forms{k}.assemble()*x,AbsTol=8e-13);end
            empty=mdemat.common.fem.MassForm(space,elements=[],maxBytes=1);
            test.verifyEqual(empty.assemble(),sparse(space.NGlobalDofs,space.NGlobalDofs));
        end
    end
end
