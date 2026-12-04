classdef TestInterlevelMeshSamples < matlab.unittest.TestCase
    methods (Test)
        function simplexRefinementSamplesTheSamePhysicalPolynomial(test)
            for d=1:3
                mesh=mdemat.common.geometry.boxMesh(repmat([0,1],1,d),2*ones(1,d),type="unstructured");
                types=["interval","triangle","tetrahedron"];
                coarse=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement(types(d),2));
                fine=coarse.refine(1);
                f=@(X)[1+sum(X.^2,1);2-sum(X,1)];
                a=coarse.fit(f);b=fine.fit(f);
                samples=mdemat.common.fem.interlevelSamples(fine,b,coarse,a,3);
                test.verifyEqual(samples.Fine,samples.Coarse,'AbsTol',2e-11);
                test.verifyEqual(sum(samples.Weights),1,'AbsTol',2e-12);
            end
        end

        function discontinuousCoarseTracesAreNeverAveraged(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;1,0;0,1;1,1],[1,2,3;2,4,3]);
            coarse=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",0));
            fine=coarse.refine(1);
            f=@(X)2+5*(sum(X,1)>1);
            samples=mdemat.common.fem.interlevelSamples(fine,fine.fit(f),coarse,coarse.fit(f),3);
            test.verifyEqual(samples.Fine,samples.Coarse,'AbsTol',2e-12);
            values=reshape(samples.Coarse,1,[]);
            test.verifyEqual(values,2+5*(sum(samples.Coordinates,1)>1),'AbsTol',2e-12);
        end

        function intersectingButNonnestedCellsAreRejected(test)
            V=[0,0;1,0;0,1;1,1];element=mdemat.common.fem.modalElement("triangle",1);
            coarse=mdemat.common.fem.Space(mdemat.data.mesh.Triangulation(V,[1,2,3;2,4,3]),element);
            fine=mdemat.common.fem.Space(mdemat.data.mesh.Triangulation(V,[1,2,4;1,4,3]),element);
            test.verifyError(@()mdemat.common.fem.interlevelSamples( ...
                fine,fine.fit(1),coarse,coarse.fit(1),2),'mdemat:analysis:NonNestedMesh');
        end

        function sparseComplexCoefficientsHaveDensePhysicalSampleAxes(test)
            mesh=mdemat.common.geometry.boxMesh([0,1,0,1],[2,2],type="unstructured");
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",2));
            c=space.fit(@(X)(1+sum(X.^2,1))*(1+1i));
            plan=mdemat.common.fem.samplingPlan(space,3);
            a=mdemat.common.fem.sampleField(space,sparse(c),plan);
            b=mdemat.common.fem.sampleField(space,full(c),plan);
            test.verifyEqual(a,b,'AbsTol',3e-12);test.verifyFalse(issparse(a));
            X=[.12,.32;.11,.24];
            a=mdemat.common.fem.evaluateAtPoints(space,sparse(c),X);
            b=mdemat.common.fem.evaluateAtPoints(space,full(c),X);
            test.verifyEqual(a,b,'AbsTol',3e-12);
            for derivative=["gradient","hessian"]
                if derivative=="gradient",method=@mdemat.common.fem.evaluateGradient;
                else,method=@mdemat.common.fem.evaluateHessian;end
                a=method(space,sparse(c),plan.Nodes);b=method(space,full(c),plan.Nodes);
                test.verifyEqual(a,b,'AbsTol',3e-12);
            end
        end
    end
end
