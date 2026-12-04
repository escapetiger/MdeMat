classdef TestMacroMicroProjectionOwnership < matlab.unittest.TestCase
    methods (TestClassSetup)
        function helpers(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function actualProjectionStageUsesPrivateParametersAndLocalScratch(test)
            archived=fixtureState();
            macro=mdemat.common.spm.angularSpace(1,2,reduction='symmetry',np=4);
            micro=mdemat.common.spm.angularSpace(1,3,reduction='symmetry',np=4);
            base=mdemat.application.radiation.MacroMicroState(archived.XDisc, ...
                mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
            state=ProjectionStateProbe(base.XDisc,base.VDisc.copy());
            state.Dofs=base.Dofs;state.Levels=base.Levels;state.Decomposition=base.Decomposition;
            state.Cache=struct('Sentinel',17);state.Status=state.IsAllComputed;
            before=state.captureWorkspace();field=@(X,V) 1+.1*X(1,:)+.2*V(1,:);
            actual=state.macroFit(field);expected=base.macroFit(field);
            test.verifyEqual(actual,2*expected,AbsTol=3e-12);
            test.verifyEqual(state.captureWorkspace(),before);
            test.verifyEqual(state.microFit(field),base.microFit(field),AbsTol=3e-12);
            test.verifyEqual(state.captureWorkspace(),before);
        end
        function archivedUnderresolvedModalRuleRejectsBothProjectionPaths(test)
            % This fixed historical record has three modal coefficients but
            % only the two S^0 sampling nodes. Import does not assert that
            % these samples define an invertible fitting problem.
            state=fixtureState();field=@(X,V) 1+.1*X(1,:)+.2*V(1,:);
            test.verifyEqual(state.NVMicroDofs,3);
            test.verifyEqual(state.VDisc.Rhs.Projection.NPoints,2);
            state.lazyFit(field);before=state.captureWorkspace();
            test.verifyError(@()state.microImpl(),'mdemat:linalg:RankDeficient');
            test.verifyEqual(state.captureWorkspace(),before);
            test.verifyError(@()state.microFit(field),'mdemat:linalg:RankDeficient');
            test.verifyEqual(state.captureWorkspace(),before);
        end
        function failedSamplingNeverLeavesHalfProjectionOnOwner(test)
            state=fixtureState();state.Cache=struct('Sentinel',19);state.Status=state.IsAllComputed;
            before=state.captureWorkspace();
            test.verifyError(@()state.macroFit(@rejectSample),'mdemat:test:ProjectionSample');
            test.verifyEqual(state.captureWorkspace(),before);
            test.verifyNotEmpty(state.macroFit(@(X,V) ones(1,size(X,2))+0*V(1,:)));
            test.verifyEqual(state.captureWorkspace(),before);
        end
        function callbackCannotReenterOrReplaceProjectionOwnerCache(test)
            state=fixtureState();state.Cache=struct('Sentinel',23);state.Status=state.IsAllComputed;
            before=state.captureWorkspace();
            for operation=["reset","evaluate","lazy","cache","scaling"]
                callback=@(X,V) reenter(state,X,V,operation);
                test.verifyError(@()state.macroFit(callback),'mdemat:radiation:ProjectionBusy');
                test.verifyEqual(state.captureWorkspace(),before);
            end
            test.verifyNotEmpty(state.macroFit(@(X,V) ones(1,size(X,2))+0*V(1,:)));
        end
    end
end
function state=fixtureState()
filename=fullfile(fileparts(fileparts(mfilename('fullpath'))),'fixtures','records','state-macro-micro.mat');
state=mdemat.application.radiation.MacroMicroState.load(filename);
end
function value=rejectSample(~,~)
value=[];error('mdemat:test:ProjectionSample','Intentional sample failure.');
end
function value=reenter(state,X,V,operation)
switch operation
    case "reset",state.reset();
    case "evaluate",state.microFit(@(X,V) ones(1,size(X,2))+0*V(1,:));
    case "lazy",state.lazyFEval(@(X,V) ones(1,size(X,2))+0*V(1,:));
    case "cache",state.Cache=struct();
    case "scaling",state.setScaling(2);
end
value=ones(1,size(X,2))+0*V(1,:);
end
