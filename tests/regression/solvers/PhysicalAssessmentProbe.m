classdef PhysicalAssessmentProbe < mdemat.custom.execution.Scheme
    %PHYSICALASSESSMENTPROBE Declare physical labels independent of DOF columns.
    methods
        function obj = PhysicalAssessmentProbe(varargin)
            obj@mdemat.custom.execution.Scheme(varargin{:});
            obj.completeConstruction('PhysicalAssessmentProbe');
        end

        function sample = samplePhysicalAssessment(~,~,~,~,~)
            sample = struct('ComponentIds',[2,4],'Values',[3,4;0,2], ...
                'Reference',zeros(2),'Weights',[1,1], ...
                'Comparison','exact','ReferenceId','independent labelled values');
        end
    end
end
