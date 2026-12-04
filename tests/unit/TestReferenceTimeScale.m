classdef TestReferenceTimeScale < matlab.unittest.TestCase
    % Reference clocks use their physical scale, including exact zero.
    methods (Test)
        function savedNodalReferencesKeepTheActualScaleAndPortableFiltering(test)
            for time=[1e-20,1e-18,2^-200,2^-40,1,2^40,2^200]
                [result,view]=nodalResult(time);
                for referenceTime=[time,time+16*eps(time)]
                    result.Details.References=packet(view.Id,referenceTime);
                    frame=mdemat.application.experiment.resultFrame(result,view);
                    test.verifyNumElements(frame.Data.References,1);
                    test.verifyEqual(frame.Data.References.Time,referenceTime);
                end
                for referenceTime=[0,2*time,time+64*eps(time)]
                    result.Details.References=packet(view.Id,referenceTime);
                    frame=mdemat.application.experiment.resultFrame(result,view);
                    test.verifyEmpty(frame.Data.References);
                    test.verifyEqual(frame.Data.Time,time);
                    restored=mdemat.application.experiment.restorePortableResult( ...
                        mdemat.application.experiment.portableResult(result));
                    imported=mdemat.application.experiment.resultFrame(restored,view);
                    test.verifyEmpty(imported.Data.References);test.verifyEqual(imported.Data.Time,time);
                end
            end
        end
        function liveProducerCannotAttachAReferenceAtAnotherTinyTime(test)
            for time=[1e-20,1e-18,2^-100]
                [result,view]=nodalResult(time);
                control=mdemat.common.execution.RunControl();
                scope=mdemat.common.execution.controlScope(control); %#ok<NASGU> Own the producer-observation scope for this iteration.
                for referenceTime=[0,2*time]
                    source=referenceSource(referenceTime);
                    control.addVisualization('ReferenceSampler',source);
                    frame=mdemat.application.experiment.captureReferenceFrame(result,view);
                    test.verifyEmpty(frame.Data.References);
                    test.verifySubstring(frame.Data.Note,"mdemat:experiment:ReferenceTime");
                    test.verifyEqual(frame.Data.Time,time);
                    retained=mdemat.application.experiment.captureReferenceResult(result,source=source);
                    test.verifyTrue(any(contains(retained.Details.ReferenceErrors,"mdemat:experiment:ReferenceTime")));
                    test.verifyFalse(isfield(retained.Details,'References'));
                end
                control.addVisualization('ReferenceSampler',referenceSource(time+16*eps(time)));
                frame=mdemat.application.experiment.captureReferenceFrame(result,view);
                test.verifyNumElements(frame.Data.References,1);
                test.verifyEqual(frame.Data.Time,time);
                clear scope
            end
            [result,~]=nodalResult(0);
            rejected=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource(eps(0)));
            test.verifyFalse(isfield(rejected.Details,'References'));
            test.verifyTrue(any(contains(rejected.Details.ReferenceErrors,"mdemat:experiment:ReferenceTime")));
            [result,~]=nodalResult([]);
            static=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource([]));
            test.verifyNumElements(static.Details.References,1);test.verifyEmpty(static.Details.References.Time);
        end
        function rendererRejectsWrongTimesBeforeChangingItsNumericalArtist(test)
            plot=mdemat.application.experiment.ResultPlot(visible="off");
            test.addTeardown(@()delete(plot));
            for time=[1e-20,2^-40,1,2^100]
                [result,view]=nodalResult(time);
                good=mdemat.application.experiment.resultFrame(result,view);
                good.Data.References=packet(view.Id,time);
                plot.update(good,drawMode="flush");
                line=findall(plot.Figure,'Tag','MdeMatNumeric');test.assertNumElements(line,1);
                saved=line.YData;
                for referenceTime=[0,2*time,time+64*eps(time)]
                    bad=good;bad.Data.Samples.Values=99+bad.Data.Samples.Values;
                    bad.Data.References.Time=referenceTime;
                    test.verifyError(@()plot.update(bad),'mdemat:experiment:ReferenceTime');
                    test.verifyEqual(line.YData,saved);
                end
            end
        end
        function savedIndependentReferenceViewsRejectTheWrongAcceptedClock(test)
            for time=[1e-20,2^-60,1,2^80]
                [result,numeric]=planarResult(time);
                data=mdemat.application.experiment.resultViewData(result,numeric);
                reference=packet(numeric.Id,time);reference.Samples=data.Samples;
                reference.X=[];reference.Y=[];result.Details.References=reference;
                presentation=mdemat.application.experiment.resultPresentation(result);
                view=presentation.Views([presentation.Views.Kind]=="reference");
                test.assertNumElements(view,1);
                frame=mdemat.application.experiment.captureReferenceFrame(result,view);
                test.verifyEqual(frame.Data.Time,time);
                for referenceTime=[0,2*time,time+64*eps(time)]
                    result.Details.References.Time=referenceTime;
                    test.verifyError(@()mdemat.application.experiment.captureReferenceFrame(result,view), ...
                        'mdemat:experiment:ReferenceTime');
                end
            end
        end
        function zeroAndStaticTimesRemainDistinctFromPositiveSubnormalTime(test)
            smallest=eps(0);
            for pair={[0,smallest],[smallest,0]}
                times=pair{1};[result,view]=nodalResult(times(1));
                result.Details.References=packet(view.Id,times(2));
                frame=mdemat.application.experiment.resultFrame(result,view);
                test.verifyEmpty(frame.Data.References);test.verifyEqual(frame.Data.Time,times(1));
            end
            [result,view]=nodalResult([]);result.Details.References=packet(view.Id,[]);
            frame=mdemat.application.experiment.resultFrame(result,view);
            test.verifyNumElements(frame.Data.References,1);test.verifyEmpty(frame.Data.Time);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");
            test.verifyNumElements(findall(plot.Figure,'Tag','MdeMatReference'),1);
            result.Details.References.Time=0;
            stale=mdemat.application.experiment.resultFrame(result,view);
            test.verifyEmpty(stale.Data.References);
            [result,numeric]=planarResult([]);data=mdemat.application.experiment.resultViewData(result,numeric);
            reference=packet(numeric.Id,[]);reference.Samples=data.Samples;reference.X=[];reference.Y=[];
            result.Details.References=reference;p=mdemat.application.experiment.resultPresentation(result);
            view=p.Views([p.Views.Kind]=="reference");
            frame=mdemat.application.experiment.captureReferenceFrame(result,view);
            test.verifyEmpty(frame.Data.Time);
        end
        function fixedSchemeReferencesUseTheSamePhysicalClockRule(test)
            scheme=mdemat.custom.execution.Scheme();test.addTeardown(@()delete(scheme));
            sample=mdemat.data.sample.fieldSamples([1,2,3],coordinates=[0,.4,1],connectivity=[1,2;2,3]);
            for time=[1e-20,1e-18,2^-50,1,2^80]
                request=struct('Field',"U",'Component',1,'Time',time,'Samples',sample);
                for referenceTime=[0,2*time,time+64*eps(time)]
                    setFixed(scheme,referenceTime,sample);
                    test.verifyEmpty(scheme.sampleDisplayReference(request));
                end
                setFixed(scheme,time+16*eps(time),sample);
                answer=scheme.sampleDisplayReference(request);
                test.verifyEqual(answer.Time,time+16*eps(time));test.verifyEqual(answer.Samples.Values,sample.Values);
                test.verifyEqual(answer.Kind,"numerical");test.verifySubstring(answer.Label,"Numerical reference");
            end
            setFixed(scheme,eps(0),sample);request.Time=0;
            test.verifyEmpty(scheme.sampleDisplayReference(request));
        end
    end
end

function [result,view]=nodalResult(time)
grid=mdemat.data.mesh.Grid({[0,.4,1]});
result=mdemat.common.execution.exampleResult("parabolic","time-scale","structured", ...
    solution=struct('Grid',grid,'Values',[1;2;3],'Time',time));
presentation=mdemat.application.experiment.resultPresentation(result);
view=presentation.Views(find([presentation.Views.Kind]=="fdm",1));
end

function [result,view]=planarResult(time)
grid=mdemat.data.mesh.Grid({[0,1],[0,1]});
result=mdemat.common.execution.exampleResult("parabolic","time-scale","structured", ...
    solution=struct('Grid',grid,'Values',[1;2;3;4],'Time',time));
presentation=mdemat.application.experiment.resultPresentation(result);
view=presentation.Views(find([presentation.Views.Kind]=="fdm",1));
end

function reference=packet(target,time)
reference=struct('Id',target+":reference",'Label',"Saved reference",'Kind',"numerical", ...
    'Time',time,'Samples',[],'X',[0,.4,1],'Y',[1,2,3], ...
    'TargetViewId',target,'Style',struct(),'NumericStyle',struct());
end

function source=referenceSource(time)
source=struct('Fields',"Values",'Label',"Declared analytic reference",'Kind',"analytic", ...
    'Sample',@(~)struct('Time',time,'Values',[1,2,3]));
end

function setFixed(scheme,time,sample)
scheme.setObservation('Plot',struct('FixedData', ...
    struct('Fine',struct('Time',time,'Data',struct('U',sample)))));
end
