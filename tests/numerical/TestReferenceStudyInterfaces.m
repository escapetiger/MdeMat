classdef TestReferenceStudyInterfaces < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableRetainedReference(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'third_party','ganapol')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'third_party','ganapol','utils')));
        end
    end
    methods (Test)
        function lobattoHelperRetainsOrientedPhysicalAndAverageMoments(test)
            [x,w]=gaussloba(5,-2,3,false);
            test.verifyEqual(size(x),[5,1]);
            test.verifyLessThan(max(diff(x)),0);
            for degree=0:7
                test.verifyEqual(sum(w.*x.^degree), ...
                    (3^(degree+1)-(-2)^(degree+1))/(degree+1),'AbsTol',3e-11);
            end
            [reverse,weights]=gaussloba(5,3,-2,false);
            test.verifyEqual(reverse,flipud(x),'AbsTol',2e-15);
            test.verifyEqual(sum(weights.*reverse.^3),-sum(w.*x.^3),'AbsTol',2e-13);
            [midpoint,average]=gaussloba(1,-2,3,true);
            test.verifyEqual(midpoint,0.5); test.verifyEqual(average,1);
            test.verifyError(@()gaussloba(2,1,1,true),'mdemat:ganapol:DegenerateAverage');
            test.verifyError(@()gaussloba(4097),'mdemat:ganapol:QuadratureBudget');
        end

        function periodicAngularVariationIncludesItsClosingEdge(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers','methodDemos','angular')));
            result=angularRepresentationStudy(plot=false, research=struct('study',struct('referencePoints',24,'dofs',3,'verbose',false)));
            result=result.Details;
            for profile=1:numel(result.caseNames)
                exact=result.exactValues(profile,:);
                referenceVariation=norm(exact-circshift(exact,1),1);
                for representation=1:numel(result.configurationNames)
                    values=reshape(result.values(profile,representation,1,:),1,[]);
                    variation=norm(values-circshift(values,1),1);
                    expected=max(variation-referenceVariation,0)/(referenceVariation+1e-14);
                    test.verifyEqual(result.penaltyTV(profile,representation,1),expected,'AbsTol',3e-12);
                    shifted=circshift(values,5);
                    test.verifyEqual(norm(shifted-circshift(shifted,1),1),variation,'AbsTol',3e-12);
                end
            end
        end

        function retainedDriverOwnsItsWindowAndRespectsHeadlessDefault(test)
            oldVisible=get(groot,'DefaultFigureVisible');
            test.addTeardown(@()set(groot,'DefaultFigureVisible',oldVisible));
            set(groot,'DefaultFigureVisible','off');
            original=findall(groot,'Type','figure');
            test.addTeardown(@()removeCreated(original));
            sentinel=figure('Visible','off'); axesHandle=axes(sentinel);
            lineHandle=plot(axesHandle,[0,1],[2,3]);
            result=ganapolPlaneBeamScatteringStudy(plot=true,research=struct('study',struct('maxPoints',1)));
            test.verifyTrue(isgraphics(sentinel));
            test.verifyEqual(lineHandle.YData,[2,3]);
            created=setdiff(findall(groot,'Type','figure'),[original;sentinel]);
            test.verifyNumElements(created,1);
            test.verifyEqual(string(get(created,'Visible')),"off");
            test.verifyEqual(size(result.Solution,2),1);
        end
    end
end
function removeCreated(original)
created=setdiff(findall(groot,'Type','figure'),original);
delete(created);
end
