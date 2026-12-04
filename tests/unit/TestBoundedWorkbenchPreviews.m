classdef TestBoundedWorkbenchPreviews < matlab.unittest.TestCase
    % Display budgets never change the mathematical records being inspected.
    methods (Test)
        function wideTablesHaveBoundedRowsAndColumnsWithoutChangingTheirData(test)
            source=array2table(reshape(1:10000,100,100));
            source.Properties.UserData=struct('ErrorScope',"Spatial discretization error");
            original=source;
            [view,description]=mdemat.application.experiment.previewTable(source,7,maxColumns=5);
            test.verifySize(view,[7,5]);
            test.verifySubstring(description,'7 / 100 rows');
            test.verifySubstring(description,'5 / 100 columns');
            test.verifyEqual(source,original);
        end
        function defaultColumnBudgetDoesNotMaterializeAnEntireWideTable(test)
            source=array2table(reshape(1:4000,10,400));
            [view,description]=mdemat.application.experiment.previewTable(source);
            test.verifyEqual(size(view,1),height(source));
            test.verifyLessThan(size(view,2),width(source));
            test.verifySubstring(description,sprintf('%d / 400 columns',size(view,2)));
            test.verifyEqual(str2double(view(3,2)),source{3,2});
        end
        function longTextAndComplexValuesRemainExactOutsideThePreview(test)
            text=repmat("研究",1,100000);text=join(text,"");
            source=table([1+2i;3-4i],[text;"短文本"], ...
                'VariableNames',{'Complex','Description'});
            original=source;
            [view,~]=mdemat.application.experiment.previewTable(source,maxCellCharacters=80);
            test.verifySubstring(view(1,1),'i');
            test.verifyLessThanOrEqual(max(strlength(view),[],'all'),80);
            test.verifySubstring(view(1,2),'...');
            test.verifyEqual(source,original);
        end
        function nestedTextArraysAreSummarizedWithoutLosingOriginalValues(test)
            source=table({["left","right"];["third","fourth"]}, ...
                'VariableNames',{'Sets'});original=source;
            view=mdemat.application.experiment.previewTable(source);
            test.verifySubstring(view(1,1),'string');
            test.verifyEqual(source,original);
        end
        function embeddedNewlinesCannotBypassTheReportLineBudget(test)
            source=struct('Text',string(repmat(sprintf('第一行\n第二行\n'),1,10000)));
            original=source;
            lines=mdemat.application.experiment.formatReport(source,maxLines=8,maxCharacters=1000);
            test.verifyLessThanOrEqual(numel(lines),8);
            test.verifyLessThanOrEqual(numel(splitlines(join(lines,newline))),8);
            test.verifyLessThanOrEqual(strlength(join(lines,newline)),1000);
            test.verifySubstring(join(lines,newline),'truncated');
            test.verifyEqual(source,original);
        end
        function aSingleLargeStringCannotBypassTheCharacterBudget(test)
            source=struct('Description',string(repmat('数',1,1000000)),'Residual',1e-17);
            original=source;
            lines=mdemat.application.experiment.formatReport(source,maxCharacters=1200);
            test.verifyLessThanOrEqual(strlength(join(lines,newline)),1200);
            test.verifySubstring(join(lines,newline),'truncated');
            test.verifyEqual(source,original);
        end
        function minimalBudgetsStillReturnBoundedExplicitNotices(test)
            record=struct('A',1,'B',2,'C',3);
            lines=mdemat.application.experiment.formatReport(record,maxLines=1,maxCharacters=40);
            test.verifyNumElements(lines,1);
            test.verifyLessThanOrEqual(strlength(lines),40);
            test.verifySubstring(lines,'truncated');
            lines=mdemat.application.experiment.formatReport(record,maxLines=1,maxCharacters=1);
            test.verifyNumElements(lines,1);test.verifyEqual(strlength(lines),1);
        end
        function missingStringsRemainExplicitWithoutBreakingDisplayBudgets(test)
            text=[string(missing);"已保存"];
            source=table(text);original=source;
            view=mdemat.application.experiment.previewTable(source);
            test.verifyEqual(view(1),"<missing>");
            lines=mdemat.application.experiment.formatReport(struct('Text',text),maxCharacters=80);
            test.verifyFalse(any(ismissing(lines)));
            test.verifySubstring(join(lines,newline),'<missing>');
            test.verifyLessThanOrEqual(strlength(join(lines,newline)),80);
            test.verifyEqual(source,original);
        end
        function reportsRetainDeepPathsAndSummarizeWideTables(test)
            source=struct('Method',struct('Stage',struct('Time',.125)), ...
                'Accuracy',array2table(reshape(1:2000,20,100)));
            original=source;
            lines=mdemat.application.experiment.formatReport(source);
            text=join(lines,newline);
            test.verifySubstring(text,'Report.Method.Stage.Time = 0.125');
            test.verifySubstring(text,'32 / 100 columns');
            test.verifyFalse(contains(text,'Var100'));
            test.verifyEqual(source,original);
        end
    end
end
