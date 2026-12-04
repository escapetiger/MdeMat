classdef TestCoefficientOperations < matlab.unittest.TestCase
    % Independent contracts for explicit sample/moment/QR operations.
    methods (Test)
        function tallLeastSquaresPreservesItsUnweightedObjective(test)
            A=[1,0;1,1;1,4;1,20];b=[2;3;-1;8];
            factor=mdemat.common.linalg.factorLeastSquares(A);
            x=mdemat.common.linalg.solveLeastSquaresFactor(factor,b);
            test.verifyEqual(x,A\b,AbsTol=3e-14);
            test.verifyLessThan(norm(A'*(A*x-b)),3e-13);
            % The same factor serves trailing field axes, not one factor/field.
            fields=reshape([b,2*b+1i],4,1,2);
            y=mdemat.common.linalg.solveLeastSquaresFactor(factor,fields);
            test.verifyEqual(y,reshape(A\reshape(fields,4,2),2,1,2),AbsTol=4e-14);
        end
        function signedQuadratureRetainsItsPairingAndComplexSynthesis(test)
            Phi=[1,1,1;1i,2i,-1i];w=[1,-.5,2];c=[2+1i;-3i];
            G=mdemat.common.integrate.weightedGram(Phi,w);
            samples=Phi.'*c;
            moments=mdemat.common.integrate.sampleToMoments(samples,Phi,w);
            test.verifyEqual(moments,G*c,AbsTol=2e-14);
            factor=mdemat.common.linalg.factorLeastSquares(G);
            test.verifyEqual(mdemat.common.linalg.solveLeastSquaresFactor(factor,moments),c,AbsTol=2e-14);
        end
        function oldCoefficientTagsDecodeOnlyTheirFixedNumericGrammar(test)
            basis=mdemat.data.function.LegendreBasis(1);
            data=struct('basis',mdemat.data.function.describeRepresentation(basis), ...
                'mass',diag([2,2/3]),'design',diag([2,2/3]));
            old=struct('schemaVersion',1,'type','approximation.modal','data',data);
            definition=mdemat.internal.restoreCoefficientDefinition(old);
            test.verifyEqual(definition.RepresentationType,'modal');
            test.verifyEqual(definition.Basis.eval([-.2,.3]),basis.eval([-.2,.3]));
            invalid=old;invalid.data.mass=@sin;
            test.verifyError(@()mdemat.internal.restoreCoefficientDefinition(invalid),'mdemat:persistence:InvalidDescriptor');
            invalid=old;invalid.type='arbitrary.constructor';
            test.verifyError(@()mdemat.internal.restoreCoefficientDefinition(invalid),'mdemat:persistence:InvalidDescriptor');
        end
        function spectralNodalFittingPreservesSamplesAndRejectsMomentConfusion(test)
            basis=mdemat.data.function.LegendreBasis(1);x=[-1,-.2,.4,1];
            V=basis.eval(x).';
            space=mdemat.common.spm.SpectralSpace(basis,[],[],[], ...
                representation='nodal',design=V);
            c=[2+1i;-3];samples=V*c;
            test.verifyEqual(space.fitSamples(samples),c,AbsTol=3e-14);
            modal=mdemat.common.spm.SpectralSpace(basis,[],[],[],mass=eye(2));
            test.verifyError(@()modal.fitSamples(c),'mdemat:spm:SampleFunctionals');
        end
        function compiledFamiliesAreOwnedAndRestoredWithoutCommonRouters(test)
            families={mdemat.data.function.CompiledOrthogonalBasis(3,'monic_unit_legendre'), ...
                mdemat.data.function.CompiledInterpolationBasis(3,'unit_gauss_legendre_lagrange')};
            for j=1:numel(families)
                a=families{j};record=mdemat.data.function.describeRepresentation(a);
                b=mdemat.data.function.restoreRepresentation(record);
                test.verifyClass(b,class(a));
                test.verifyEqual(b.eval([-.3,.1,.4]),a.eval([-.3,.1,.4]));
                record.data.definition.functionText{1}='@(x)666+0*x';
                test.verifyError(@()mdemat.data.function.restoreRepresentation(record),'mdemat:persistence:ResourceChanged');
            end
        end
    end
end
