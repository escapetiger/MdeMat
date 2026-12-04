classdef StudySchemeProbe < mdemat.custom.execution.Scheme
    methods
        function obj = StudySchemeProbe(varargin)
            obj@mdemat.custom.execution.Scheme(varargin{:});
            obj.completeConstruction('StudySchemeProbe');
        end
    end
    methods (Access = protected)
        function obj = setup(obj)
            setup@mdemat.custom.execution.Scheme(obj);
            obj.addConfig('L', default=2, ...
                validator=@(value) isnumeric(value) && isscalar(value) && value == 2);
            mdemat.custom.execution.defineStudyInputs(obj, 'plasma');
        end
    end
end
