classdef TestSymbolicContracts < matlab.unittest.TestCase
    methods (TestClassSetup)
        function requireSymbolic(test)
            test.assertTrue(logical(license('test','Symbolic_Toolbox')));
        end
    end
    methods (Test)
        function structuralBindingsAndIndependentCompilationHaveExplicitIdentity(test)
            x=sym('x','real');
            basis=mdemat.common.symbolic.LegendreBasis(x,2,lower=2,upper=5);
            old=mdemat.common.symbolic.compileFunction(basis,1);
            test.verifyTrue(rejectBoundAssignment(basis)); test.verifyEqual(basis.Lower,2);
            oldValue=old.Handles{2,1}([2,3]);
            basis.Expressions=[x;x^2];
            test.verifyFalse(isprop(basis,'Handles'));
            test.verifyEqual(old.Handles{2,1}([2,3]),oldValue);
            fresh=mdemat.common.symbolic.compileFunction(basis,1);
            test.verifyEqual(fresh.Handles{2,2}([2,3]),[4,6]);
            test.verifyNotEqual(fresh.SourceIdentity,old.SourceIdentity);
            folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s'));
            test.verifyError(@() mdemat.common.symbolic.saveFunction(basis,fullfile(folder,'stale'),compiled=old), ...
                'mdemat:symbolic:StaleCompilation');
            test.verifyEmpty(dir(fullfile(folder,'*.mat')));
        end
        function expressionFailureDoesNotDiscardAuthorDefinitionOrExternalRecord(test)
            x=sym('x','real'); y=sym('y','real');
            basis=mdemat.data.function.SymbolicFunction(x); basis.Expressions=x^2;
            compiled=mdemat.common.symbolic.compileFunction(basis);
            identity=basis.DefinitionIdentity;
            test.verifyError(@() setBadExpressions(basis,x+y),'mdemat:symbolic:Expressions');
            test.verifyEqual(basis.Expressions,x^2); test.verifyEqual(basis.DefinitionIdentity,identity);
            test.verifyEqual(compiled.Handles{1,1}([2,3]),[4,9]);
            test.verifyError(@() mdemat.common.symbolic.compileFunction(basis,4,maxHandles=2),'mdemat:symbolic:CompileBudget');
            test.verifyEqual(basis.DefinitionIdentity,identity);
        end
        function physicalMonicLeadingCoefficientsAreExact(test)
            x=sym('x','real');
            basis=mdemat.common.symbolic.LegendreBasis(x,12,isMonic=true,lower=2,upper=5);
            coefficients=coeffs(expand(basis.Expressions(end)),x,'All'); test.verifyEqual(coefficients(1),sym(1));
            hermite=mdemat.common.symbolic.HermiteBasis(x,20,isNormalized=true);
            coefficients=coeffs(hermite.Expressions(end),x,'All');
            test.verifyTrue(isAlways(coefficients(1)==1/sqrt(factorial(sym(20)))));
        end
        function stringFilenamesExplicitOverwriteAndSavedDefinitionHaveExactIdentity(test)
            folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s'));
            x=sym('x','real'); basis=mdemat.data.function.SymbolicFunction(x); basis.Expressions=x^2;
            compiled=mdemat.common.symbolic.compileFunction(basis,1); file=string(fullfile(folder,'symbolic'));
            mdemat.common.symbolic.saveFunction(basis,file,compiled=compiled);
            test.verifyTrue(isfile(file+'.mat'));
            first=load(file+'.mat','metadata'); test.verifyFalse(isfield(first.metadata,'handles'));
            basis.Expressions=x^3; compiled=mdemat.common.symbolic.compileFunction(basis,2);
            test.verifyError(@() mdemat.common.symbolic.saveFunction(basis,file,compiled=compiled),'mdemat:symbolic:FileExists');
            test.verifyEqual(load(file+'.mat','metadata'),first);
            mdemat.common.symbolic.saveFunction(basis,file,compiled=compiled,overwrite=true);
            prototype=mdemat.data.function.SymbolicFunction();
            [restored,rebuilt]=mdemat.common.symbolic.loadFunction(prototype,file);
            test.verifyEqual(restored.Expressions,x^3); test.verifyEqual(rebuilt.Handles{1,3}([2,3]),[12,18]);
            test.verifyEmpty(prototype.Expressions);
        end
        function legacyAuthorVersionsRecompileAndRejectPartialCandidates(test)
            folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s'));
            x=sym('x','real'); prototype=mdemat.data.function.SymbolicFunction(x); prototype.Expressions=x;
            for version=[1,2]
                metadata=struct('schemaVersion',version,'ownerClass','mdemat.common.symbolic.SymbolicFunction', ...
                    'nDims',1,'nCodims',1,'variables',x,'expressions',x^3, ...
                    'handles',{{@(x)999+0*x,@(x)999+0*x,@(x)999+0*x}});
                file=fullfile(folder,sprintf('v%d.mat',version)); save(file,'metadata');
                [restored,compiled]=mdemat.common.symbolic.loadFunction(prototype,file);
                test.verifyEqual(restored.Expressions,x^3);
                test.verifyEqual(compiled.Handles{1,1}([2,3]),[8,27]);
                test.verifyEqual(compiled.Handles{1,3}([2,3]),[12,18]);
                test.verifyEqual(prototype.Expressions,x);
                test.verifyError(@() mdemat.common.symbolic.loadFunction(prototype,file,maxHandles=2),'mdemat:symbolic:CompileBudget');
                test.verifyEqual(prototype.Expressions,x);
            end
            fixed=mdemat.common.symbolic.LegendreBasis(x,2);
            test.verifyError(@() mdemat.common.symbolic.loadFunction(fixed,file),'mdemat:symbolic:StructuralIdentity');
            test.verifyEqual(fixed.NCodims,3);
        end
        function definitionOnlyConstantsAndMultivariableRejectionRemainExplicit(test)
            constant=mdemat.data.function.SymbolicFunction(); constant.Expressions=sym(3);
            compiled=mdemat.common.symbolic.compileFunction(constant);
            test.verifyEqual(compiled.Handles{1,1}(),3);
            xy=sym('z',[2,1],'real'); multi=mdemat.data.function.SymbolicFunction(xy); multi.Expressions=sum(xy);
            test.verifyError(@() mdemat.common.symbolic.compileFunction(multi,1), ...
                'mdemat:common:symbolic:SymbolicFunction:NotCompilable');
        end
        function currentAuthorFilesExportThroughTheStrictNumericGrammar(test)
            folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s'));
            source=fullfile(folder,'author'); destination=fullfile(folder,'numeric'); mkdir(source);
            x=sym('x','real'); basis=mdemat.common.symbolic.LegendreBasis(x,2,isNormalized=true);
            compiled=mdemat.common.symbolic.compileFunction(basis,1);
            mdemat.common.symbolic.saveFunction(basis,fullfile(source,'normal_legendre.mat'),compiled=compiled);
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            savedPath=path; restorePath=onCleanup(@() path(savedPath));
            addpath(fullfile(root,'buildUtilities'));
            report=exportBasisResources(sourceDirectory=string(source),destinationDirectory=string(destination), ...
                provenanceFile=string(fullfile(folder,'provenance.json')));
            test.verifyEqual(report.nCodims,3);
            saved=load(fullfile(destination,'normal_legendre.mat'),'metadata');
            handles=mdemat.data.function.CompiledFunction.compileResource(saved.metadata,1,3);
            points=[-0.3,0.2];
            test.verifyEqual(handles{3,2}(points),compiled.Handles{3,2}(points),AbsTol=2e-15);
            test.verifyFalse(isfield(saved.metadata,'expressions'));
        end
        function invalidInputsFailBeforeMeaninglessSymbolicConstruction(test)
            x=sym('x','real');
            test.verifyError(@() mdemat.common.symbolic.FourierBasis(x,2,lower=2,upper=1),'MdeMat:Symbolic:Interval');
            test.verifyError(@() mdemat.common.symbolic.LagrangeBasis(x,sym([1,1])),'mdemat:symbolic:Nodes');
        end
    end
end
function rejected=rejectBoundAssignment(basis)
rejected=false; try, basis.Lower=-1; catch, rejected=true; end
end
function setBadExpressions(basis,expressions), basis.Expressions=expressions; end
