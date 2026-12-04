function study = benchmarkPolynomialDerivatives(options)
%BENCHMARKPOLYNOMIALDERIVATIVES Paired recurrence-table and streamed derivative measurements.
%   The scoped reference differentiates the full three-term recurrence table.
%   Both results are checked before timing. Table-byte counts describe named
%   recurrence storage, not an instrumented process peak or every temporary.
arguments
    options.degree (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 128
    options.points (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 2048
    options.derivative (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 6
    options.repetitions (1,1) double {mustBeInteger,mustBeFinite, ...
        mustBeGreaterThanOrEqual(options.repetitions,3)} = 3
end
originalPath=path;pathGuard=onCleanup(@()path(originalPath));
addpath(fullfile(fileparts(mfilename('fullpath')),'reference'));
x=linspace(-.95,.95,options.points);
reference=TableLegendreDerivative(options.degree,isNormalized=true);
basis=mdemat.data.function.LegendreBasis(options.degree,isNormalized=true);
tableAction=@()reference.diff(x,options.derivative);
streamed=@()basis.diff(x,options.derivative);
a=tableAction();b=streamed();
relative=norm(a-b,'fro')/max(1,norm(a,'fro'));
assert(relative<=2e-13,'mdemat:benchmark:DerivativeOracle', ...
    'The streamed derivative differs from the full recurrence table.');
tableAction();streamed(); % Warm both paths before paired measurements.
samples=zeros(options.repetitions,2);
for repetition=1:options.repetitions
    if mod(repetition,2)
        samples(repetition,:)=[timeit(tableAction),timeit(streamed)];
    else
        samples(repetition,2)=timeit(streamed);
        samples(repetition,1)=timeit(tableAction);
    end
end
modes=options.degree+1;levels=options.derivative+1;
study=struct('MATLAB',version,'Computer',computer,'Degree',options.degree, ...
    'Points',options.points,'Derivative',options.derivative,'RelativeDifference',relative, ...
    'SampleSeconds',samples,'MedianSeconds',median(samples,1), ...
    'OutputBytes',8*modes*options.points, ...
    'RecurrenceTableBytes',8*modes*options.points*levels, ...
    'StreamedLiveRecurrenceTableBytes',8*3*options.points*levels, ...
    'StorageScope','Named real-double recurrence tables only; excludes output, dispatch, arithmetic temporaries and process overhead.', ...
    'PeakMeasured',false,'TimingAssertion',false);
end
