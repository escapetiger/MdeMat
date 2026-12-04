function failureRecord = reportRun(report, settings, description)
%REPORTRUN Display completed controller timing, never summing nested kernels.
failureRecord = struct('Phase', {}, 'Identifier', {}, 'Message', {});
if settings.Level == 0, return; end
try
    fprintf(settings.File, '[run] %s: %d accepted steps, %.6g s wall time.\n', ...
        report.Status, report.AcceptedStep, report.ElapsedSeconds);
    names = fieldnames(report.StageSeconds);
    for index = 1:numel(names)
        seconds = report.StageSeconds.(names{index});
        if seconds > 0
            fprintf(settings.File, '      %-15s %.6g s\n', names{index}, seconds);
        end
    end
    if report.Memory.Available
        fprintf(settings.File, '      MATLAB memory: %.3f GiB, sampled maximum %.3f GiB (not peak).\n', ...
            report.Memory.EndBytes/2^30, report.Memory.SampledMaxBytes/2^30);
    else
        fprintf(settings.File, '      MATLAB memory: n/a.\n');
    end
    if settings.Level >= 2
        fprintf(settings.File, '      State: %s; DOFs: %s.\n', ...
            description.Type, strjoin(description.DofNames, ', '));
    end
catch failure
    % A closed borrowed output stream must not replace a numerical exception.
    failureRecord = struct('Phase', 'Summary', ...
        'Identifier', failure.identifier, 'Message', failure.message);
end
end
