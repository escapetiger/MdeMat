classdef TestWeightedBoundaryGauge < matlab.unittest.TestCase
    methods (Test)
        function constantGaugeBoundaryPenaltyMatchesConstantPatch(test)
            for recipe=[false,true]
                space=makeSpace(recipe);method=makeMethod(space);c=1.7;
                pair=method.assembleWeightedPair(c,2);
                boundary=method.assembleWeightedBoundaryPair(c,2,@(X)ones(1,size(X,2)));
                test.verifyEqual(issparse(boundary{1,1}{1}),~recipe);
                coefficients=space.fit(1);M=physicalMass(space);
                expected=boundaryIntegral(space,c,@(X)2+0*X,@(X)ones(size(X)));
                test.verifyEqual(full(M*boundary{1,1}{1}),full(expected),AbsTol=3e-12);
                test.verifyEqual(full(pair{1,1}{1}*coefficients),full(boundary{1,1}{1}),AbsTol=3e-12);
            end
        end
        function variableGaugeUsesBothReciprocalBoundaryFactors(test)
            for recipe=[false,true]
                space=makeSpace(recipe);method=makeMethod(space);c=.7;
                weight=@(X)2+X(1,:);field=@(X)1+.2*X(1,:);
                pair=method.assembleWeightedPair(c,weight,dWeight=1);
                boundary=method.assembleWeightedBoundaryPair(c,weight,field);
                test.verifyEqual(issparse(boundary{1,1}{1}),~recipe);
                coefficients=space.fit(field);M=physicalMass(space);
                expected=boundaryIntegral(space,c,weight,field);
                test.verifyEqual(full(M*boundary{1,1}{1}),full(expected),AbsTol=3e-12);
                test.verifyEqual(full(pair{1,1}{1}*coefficients),full(boundary{1,1}{1}),AbsTol=3e-12);
                A=pair{2,1}{1};adjoint=pair{1,2}{1};penalty=pair{1,1}{1};
                test.verifyEqual(M*adjoint,A'*M,AbsTol=3e-11);
                u=cos((1:space.NGlobalDofs).')+1i*sin((1:space.NGlobalDofs).');
                energy=u'*M*penalty*u;
                test.verifyGreaterThan(real(energy),1e-3);
                test.verifyLessThan(abs(imag(energy)),3e-12);
                total=u'*M*(adjoint*A+penalty)*u;
                expectedEnergy=(A*u)'*M*(A*u)+energy;
                test.verifyEqual(total,expectedEnergy,AbsTol=2e-10);
            end
        end
    end
end
function space=makeSpace(recipe)
mesh=mdemat.data.mesh.Grid({[0,.2,.7,1]});
if recipe,element=mdemat.common.fem.modalElement('interval',1);
else,element=mdemat.common.fem.orthotopeExpansion(1,1);end
space=mdemat.common.fem.Space(mesh,element);
end
function method=makeMethod(space)
% Only physical boundary penalties: no interior jump can enter the patch.
method=mdemat.custom.dg.WeightedAdjointAssembly(space,'dirichlet',{'boundary','central';'central',''});
end
function matrix=physicalMass(space)
form=mdemat.common.fem.MassForm(space);matrix=form.assemble();
end
function load=boundaryIntegral(space,c,weight,field)
% Independent physical 0D face integral, with tau=1/2 at both endpoints.
% No weighted assembly/recipe flux helper participates in this reference.
load=zeros(space.NGlobalDofs,1);
for side=1:2
    if side==1,e=1;X=0;else,e=space.NMeshElements;X=1;end
    geometry=space.cellGeometry(e);xi=geometry.Jacobian\(X-geometry.Origin);
    table=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=0);
    trace=reshape(table.Values,space.NLocalDofs,1);ids=space.dofIndices(e);
    load(ids)=load(ids)+c/2*conj(trace)*field(X)/weight(X)^2;
end
end
