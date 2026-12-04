classdef Study < handle
    %STUDY Own an explicit case study, its assessments and aggregate tables.
    %   Study(cases,solveCase) retains a cell/struct case sequence and a
    %   [value,inner]=solveCase(caseValue,index) action. RUN starts a fresh
    %   study; prior results never leak into a new run. Numerical completion
    %   remains distinct from the scientific assessment returned by assess.
    %   Failed runs retain completed case values for inspection. Callbacks
    %   and arbitrary result objects are not advertised as portable snapshots.
    properties (SetAccess=private)
        Cases
        Results = cell(0,1)
        Tables = []
        Report = struct('Status','NOT_STARTED')
    end
    properties (Access=private)
        CaseAction
        Options
        Running = false
    end
    properties (Dependent, SetAccess=private)
        Status
    end
    methods
        function value=get.Status(obj),value=string(obj.Report.Status);end
        function obj=Study(cases,solveCase,options)
            arguments
                cases
                solveCase = []
                options.assess = []
                options.summary = []
                options.observer = []
                options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
                options.onFailure (1,1) string {mustBeMember(options.onFailure,["throw","continue"])} = "throw"
            end
            if ~iscell(cases)&&~isstruct(cases)
                error('mdemat:execution:StudyCases','Supply an explicit cell or struct case sequence.');
            end
            if ~isempty(solveCase)&&(~isa(solveCase,'function_handle')||~isscalar(solveCase))
                error('mdemat:execution:InvalidCallback','solveCase must be a scalar function handle.');
            end
            for name={'assess','summary','observer'}
                value=options.(name{1});
                if ~isempty(value)&&(~isa(value,'function_handle')||~isscalar(value))
                    error('mdemat:execution:InvalidCallback','%s must be a scalar function handle.',name{1});
                end
            end
            obj.Cases=cases;obj.CaseAction=solveCase;obj.Options=options;
        end
        function [results,tables,report]=run(obj)
            obj.requireIdle();obj.reset();obj.Running=true;
            guard=onCleanup(@()obj.finishRun());
            obj.Report.Status='RUNNING';
            try
                [results,tables,report]=mdemat.common.execution.runStudy(obj.Cases,@solveOne, ...
                    assess=@assessOne,summary=@(values)obj.summarize(values), ...
                    observer=@observe,runtime=obj.Options.runtime,onFailure=obj.Options.onFailure);
                obj.Results=results;obj.Tables=tables;obj.Report=report;
            catch failure
                if mdemat.common.execution.isStopped(failure)
                    control=mdemat.common.execution.currentControl();
                    if ~isempty(control)&&~isempty(fieldnames(control.LastStudy))
                        obj.Results=control.LastStudy.Results;obj.Tables=control.LastStudy.Tables;
                        obj.Report=control.LastStudy.Report;
                    else
                        obj.Report.Status='PARTIAL';
                    end
                    rethrow(failure);
                end
                obj.Report.Status='FAILED';
                obj.Report.Error=struct('Identifier',failure.identifier,'Message',failure.message);
                index=obj.Report.AttemptedCases;
                if index>0&&~strcmp(obj.Report.Cases(index).Status,'COMPLETED')
                    obj.Report.Cases(index).Status='FAILED';
                    obj.Report.Cases(index).Error=processError(failure);
                end
                rethrow(failure);
            end
            clear guard
            function [value,inner]=solveOne(item,index)
                obj.Report.AttemptedCases=index;
                [value,inner]=obj.solveCase(item,index);
                obj.Results{index}=value;
                obj.Report.Cases(index).Index=index;
                obj.Report.Cases(index).InnerReport=inner;
                obj.Report.Cases(index).Status='SOLVED';
            end
            function observation=assessOne(item,value,inner,index)
                observation=obj.assessCase(item,value,inner,index);
                obj.Report.Cases(index).Assessment=observation;
            end
            function observe(event,entry)
                obj.Report.AttemptedCases=event.Index;
                obj.Report.Cases(event.Index)=entry;
                obj.Report.CompletedCases=obj.Report.CompletedCases+strcmp(entry.Status,'COMPLETED');
                if ~isempty(obj.Options.observer),obj.Options.observer(event,entry);end
            end
        end
        function reset(obj)
            obj.requireIdle();obj.Results=cell(numel(obj.Cases),1);obj.Tables=[];
            obj.Report=struct('Status','NOT_STARTED','CompletedCases',0,'AttemptedCases',0);
            entry=struct('Index',0,'Status','NOT_RUN','Seconds',0, ...
                'InnerReport',struct(),'Assessment',struct(),'Error',struct());
            obj.Report.Cases=repmat(entry,numel(obj.Cases),1);
        end
    end
    methods (Access=protected)
        function [value,inner]=solveCase(obj,item,index)
            % The real case loop calls this method, including in subclasses.
            if isempty(obj.CaseAction)
                error('mdemat:execution:MissingCaseAction', ...
                    'Provide a case action or implement solveCase in a derived Study.');
            end
            [value,inner]=obj.CaseAction(item,index);
        end
        function observation=assessCase(obj,item,value,inner,index)
            observation=[];
            if ~isempty(obj.Options.assess)
                observation=obj.Options.assess(item,value,inner,index);
            end
        end
        function tables=summarize(obj,observations)
            tables=[];
            if ~isempty(obj.Options.summary),tables=obj.Options.summary(observations);end
        end
    end
    methods (Access=private)
        function requireIdle(obj)
            if obj.Running,error('mdemat:execution:StudyRunning','A running study cannot be reset or entered recursively.');end
        end
        function finishRun(obj),obj.Running=false;end
    end
end
