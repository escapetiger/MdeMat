function [state, tables, report] = runConvergence(scheme, state, runLevel)
%RUNCONVERGENCE Own one study scope and retain each completed solve.
%   The owning Scheme supplies its protected single-level solve closure.
%   Reference/assessment/refinement callbacks cannot reenter a public run or
%   mutate numerical/observation bindings between individual level solves.
arguments
    scheme mdemat.custom.execution.Scheme
    state mdemat.custom.execution.SpatialState
    runLevel function_handle
end
options = scheme.Observation.Analysis;
studyClock = tic;
report = struct('Schema','MdeMat.convergenceReport','Version',1, ...
    'Status','NOT_ASSESSED','RequestedLevels',options.NLevels,'ActualSolves',0, ...
    'Levels',{{}},'Assessments',struct([]),'Observations',struct([]), ...
    'ElapsedSeconds',0,'ReportingSeconds',0,'FailurePhase','','FailureLevel',[], ...
    'ErrorIdentifier','','ErrorMessage','', ...
    'ObservationErrors',struct('Phase',{},'Identifier',{},'Message',{}));
printing = scheme.Observation.Runtime.Level > 0;
tables = [];
if isempty(options.PointsPerDimension) || any(options.PointsPerDimension <= 0), return; end
names = fieldnames(options.Components);
names = names(~cellfun(@(name) isempty(options.Components.(name)),names));
if isempty(names), return; end
count = options.NLevels;
if ~isscalar(count) || ~isfinite(count) || count < 1 || count ~= fix(count)
    error('mdemat:execution:runConvergence:Levels','Use a positive integer number of observed levels.');
end
studyGuard = scheme.studyScope(); %#ok<NASGU>
observations = []; coarse = []; level = 1; lastLevel = count; phase = 'Run';
try
    % Initialization may reveal model-owned exact fields. Resolve that
    % first case, then pass an explicit finite remaining case sequence to
    % the common scheduler. Sampling/refinement remain this owner's work.
    firstStudy=mdemat.common.execution.Study({1},@performLevel);
    firstStudy.run();
    if lastLevel>1
        remainingStudy=mdemat.common.execution.Study(num2cell(2:lastLevel),@performLevel);
        remainingStudy.run();
    end
    phase = 'Summary';
    if ~isempty(observations)
        summary = mdemat.utils.analyze.summarizeConvergence(observations);
        tables = mdemat.utils.analyze.convergenceTables(summary);
        report.Assessments = summary;
        publication = tic;
        if printing
            keys = fieldnames(tables);
            for index = 1:numel(keys)
                text = evalc('disp(tables.(keys{index}));');
                emitStudy(text);
            end
            emitStudy(sprintf('[study] %d solves completed in %.6g s wall time.\n', ...
                report.ActualSolves,toc(studyClock)));
        end
        report.ReportingSeconds = toc(publication);
    end
    report.Status = 'COMPLETED';
    report.ElapsedSeconds = toc(studyClock);
    scheme.storeStudyReport(report);
catch failure
    if mdemat.common.execution.isStopped(failure)
        report.Status='PARTIAL';report.ElapsedSeconds=toc(studyClock);
        report.Observations=observations;
        if ~isempty(observations)
            summary=mdemat.utils.analyze.summarizeConvergence(observations);
            tables=mdemat.utils.analyze.convergenceTables(summary);report.Assessments=summary;
        end
        scheme.storeStudyReport(report);
        control=mdemat.common.execution.currentControl();
        if ~isempty(control)
            if isstruct(tables)&&isscalar(tables),control.publishTables(tables);end
            control.recordProcess(report,state);
        end
        rethrow(failure);
    end
    report.Status = 'FAILED'; report.FailurePhase = phase; report.FailureLevel = min(level,lastLevel);
    report.ErrorIdentifier = failure.identifier; report.ErrorMessage = failure.message;
    report.ElapsedSeconds = toc(studyClock); report.Observations = observations;
    scheme.storeStudyReport(report);
    rethrow(failure);
end

    function [value,inner] = performLevel(caseLevel,~)
        level=caseLevel;
        if level>1
            % Refine only when the next case really starts. A stopped study
            % keeps the last solved workspace, never an uncomputed fine mesh.
            phase='Refinement';coarse=state;refinementClock=tic;
            state=state.refine(1);
            report.Levels{end}.RefinementSeconds=toc(refinementClock);
        end
        phase = 'Run';
        if scheme.Observation.Runtime.Level >= 2
            emitStudy(sprintf('[study] solving level %d (total depends on references).\n',level));
        end
        [state,runReport] = runLevel(state);
        report.ActualSolves = report.ActualSolves+1;
        report.Levels{end+1} = struct('Level',level,'Run',runReport, ...
            'AssessmentSeconds',NaN,'RefinementSeconds',NaN);
        if level == 1
            exacts = scheme.Observation.Analysis.Exacts;
            needCoarse = any(cellfun(@(name) ~isfield(exacts,name) || isempty(exacts.(name)),names));
            lastLevel = count+needCoarse;
        end
        time = []; if isprop(scheme,'TDisc'), time = scheme.TDisc.Time.Now; end
        phase = 'Assessment';
        timer = scheme.getObserver('timer');
        [~,interval] = timer.start(record='Analysis');
        analysisGuard = onCleanup(@() timer.cancel(interval));
        assessmentClock = tic;
        records = mdemat.custom.execution.assessState(scheme,state,coarse,time);
        report.Levels{end}.AssessmentSeconds = toc(assessmentClock);
        timer.stop(interval=interval); clear analysisGuard
        if level > count && ~isempty(records), records = records(~strcmp({records.Comparison},'exact')); end
        if ~isempty(records)
            if isempty(observations), observations = records;
            else, observations = [observations,records];
            end
        end
        report.Observations = observations;
        report.Levels{end}.RefinementSeconds = 0;
        value=state;inner=runReport;
    end

    function emitStudy(text)
        if ~printing, return; end
        try
            fprintf(scheme.Observation.Runtime.File,'%s',text);
        catch failure
            report.ObservationErrors(end+1) = struct('Phase','StudySummary', ...
                'Identifier',failure.identifier,'Message',failure.message);
            printing = false;
        end
    end
end
