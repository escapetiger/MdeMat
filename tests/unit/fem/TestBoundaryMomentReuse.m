classdef TestBoundaryMomentReuse < matlab.unittest.TestCase
    methods (Test)
        function nativeBoundaryMomentsMatchIndependentFacePairings(test)
            for d=[2,3]
                mesh=mdemat.data.mesh.Grid.uniform(repmat([0,1],1,d),2*ones(1,d));
                base=mdemat.common.fem.orthotopeExpansion(d,1);
                space=mdemat.common.fem.Space(mesh,base);
                expected=boundaryOracle(space);
                calls=0;amplitude=1;
                assembly=mdemat.custom.dg.AdjointAssembly(space,'dirichlet',{'','central';'central',''});
                actual=assembly.assembleBoundaryPair(eye(d),@callback);
                test.verifyEqual(calls,2*d);
                for direction=1:d
                    test.verifyEqual(full(actual{2,1}{direction}),expected{direction},AbsTol=4e-12);
                    test.verifyEqual(full(actual{1,1}{direction}),zeros(size(expected{direction})),AbsTol=4e-12);
                end
                amplitude=2;twice=assembly.assembleBoundaryPair(eye(d),@callback);
                test.verifyEqual(calls,4*d);
                for direction=1:d
                    test.verifyEqual(full(twice{2,1}{direction}),2*expected{direction},AbsTol=8e-12);
                end
            end
            function values=callback(X)
                calls=calls+1;values=amplitude*field(X);
            end
        end

        function derivedMomentRecoveryRetainsEveryDirectionalStage(test)
            d=3;mesh=mdemat.data.mesh.Grid.uniform(repmat([0,1],1,d),ones(1,d));
            base=mdemat.common.fem.orthotopeExpansion(d,1);
            native=mdemat.common.fem.Space(mesh,base);expected=boundaryOracle(native);
            element=CountingMomentElement(base);space=mdemat.common.fem.Space(mesh,element);
            before=element.Calls;
            assembly=mdemat.custom.dg.AdjointAssembly(space,'dirichlet',{'','central';'central',''});
            actual=assembly.assembleBoundaryPair(eye(d),@field);
            test.verifyEqual(element.Calls-before,d*base.NFluxes);
            test.verifyEqual(element.FluxDataCalls,0);
            for direction=1:d
                test.verifyEqual(full(actual{2,1}{direction}),element.Scale*expected{direction},AbsTol=8e-12);
            end
        end

        function derivedTraceGetterAndAcceptedWorkspaceRemainUnchanged(test)
            base=mdemat.common.fem.orthotopeExpansion(1,1);
            element=CountingMomentElement(base);element.Scale=1;
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4),element);
            macro=mdemat.common.spm.angularSpace(1,2,reduction='symmetry',np=4);
            micro=mdemat.custom.kinetic.angularSamples(1,3,reduction='symmetry');
            state=mdemat.application.radiation.MacroMicroState(space, ...
                mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
            state.Dofs.U=zeros(space.NGlobalDofs,macro.NDofs);
            state.Dofs.G=zeros(space.NGlobalDofs,micro.NDofs);
            before=state.captureWorkspace();calls=0;
            U=state.macroTraceEvaluate(1,@boundary);
            G=state.microTraceEvaluate(1,@boundary);
            left=macro.Projection;right=micro.Projection;
            % The original trace keeps prescribed zero-velocity ties; only
            % strictly outgoing velocities are replaced by the internal zero.
            fm=(1+.2*state.VLhsNodes+.3*state.VLhsNodes.^2).*(state.VLhsNodes>=0);
            fg=(1+.2*state.VRhsNodes+.3*state.VRhsNodes.^2).*(state.VRhsNodes>=0);
            moments=(conj(left.Values).*left.Weights)*fm.';
            coefficients=macro.Mass\moments;
            expectedU=(macro.Mass*coefficients).';
            expectedG=fg-coefficients.'*macro.Basis.eval(right.Nodes);
            test.verifyEqual(U,expectedU,AbsTol=3e-12);
            test.verifyEqual(G,expectedG,AbsTol=3e-12);
            test.verifyEqual(calls,4);
            test.verifyEqual(element.FluxDataCalls,0);
            test.verifyEqual(state.captureWorkspace(),before);
            function values=boundary(x,v)
                calls=calls+1;values=(1+.1*x(1,:)).*(1+.2*v(1,:)+.3*v(1,:).^2);
            end
        end
    end
end

function values=field(X)
values=[1+sum(X,1);(.2+.7i)*(1+X(1,:))];
end

function result=boundaryOracle(space)
% Separate dense reference-cell moment solve followed by literal cell loads.
% No assembly, project/solveMoments or scatter helper is used by the oracle.
d=space.NDims;nl=space.NLocalDofs;result=repmat({zeros(space.NGlobalDofs,2)},1,d);
for face=1:space.Element.NFluxes
    elements=space.Mesh.getBoundaryElements(face);rule=space.Element.Flux(face);
    coordinates=reshape(space.Mesh.collocate(rule.Nodes,elements),d,[]);
    moments=(conj(rule.Values).*rule.Weights)*reshape(field(coordinates).',rule.NPoints,[]);
    coefficients=reshape(space.Element.Mass\moments,nl,numel(elements),2);
    normals=space.Mesh.computeOutwardNormals(elements,face);
    ratios=reshape(space.Mesh.computeFaceScalingFactors(elements,face),1,[]);
    for k=1:numel(elements)
        ids=space.dofIndices(elements(k));normal=normals(:,min(k,size(normals,2)));
        ratio=ratios(min(k,numel(ratios)));
        for direction=1:d
            result{direction}(ids,:)=result{direction}(ids,:)+ ...
                reshape(coefficients(:,k,:),nl,2)*(ratio*normal(direction));
        end
    end
end
end
