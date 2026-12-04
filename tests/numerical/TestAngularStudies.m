classdef TestAngularStudies < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableActualStudyEntrypoints(testCase)
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'tests','helpers','methodDemos','angular')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'toolbox','examples','radiation')));
        end
    end

    methods (Test)
        function fourierProjectionAndNodalResidualUseTheSameAngleChart(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            before = findall(groot, 'Type', 'figure');
            result = angularApproximationStudy(plot=false, outputDirectory="", research=struct('study',struct('referencePoints',192,'modalOrders',[2, 3],'nodalDofs',[4, 8],'hybridConfigurations',[2, 4; 3, 8],'verbose',false)));
            result=result.Details;
            theta = result.theta;
            equilibrium = 1/(2*pi);
            lowModes = equilibrium*(1+0.5*cos(theta)+0.2*sin(theta));
            exact = lowModes+0.3*equilibrium*cos(2*theta);
            testCase.verifyEqual(result.exactValues(1, :), exact, 'AbsTol', 2e-15);
            testCase.verifyEqual(reshape(result.modalValues(1, 1, :), 1, []), ...
                lowModes, 'AbsTol', 2e-13);
            testCase.verifyEqual(reshape(result.modalValues(1, 2, :), 1, []), ...
                exact, 'AbsTol', 2e-13);
            omittedModeError = 0.3/sqrt(2+0.5^2+0.3^2+0.2^2);
            testCase.verifyEqual(result.errModal(1, 1), omittedModeError, 'AbsTol', 2e-13);
            testCase.verifyLessThan(result.errModal(1, 2), 2e-13);
            testCase.verifyEqual(sum(result.exactValues, 2)*(2*pi/192), ...
                [1; 1; 1; 1.5], 'AbsTol', 2e-13);

            % Original angular nodes retain their pi/6 shift and ordering.
            % Compare evaluated fields, never assume that RBF DOFs are samples.
            for index = 1:2
                count = result.nvList(index);
                columns = 1+mod(192/12+(0:count-1)*(192/count), 192);
                samples = reshape(result.nodalValues(:, index, :), 4, []);
                testCase.verifyEqual(samples(:, columns), ...
                    result.exactValues(:, columns), 'AbsTol', 2e-12);
                hybrid = reshape(result.hybridValues(:, index, :), 4, []);
                testCase.verifyEqual(hybrid(:, columns), ...
                    result.exactValues(:, columns), 'AbsTol', 2e-12);
            end
            testCase.verifyEqual(findall(groot, 'Type', 'figure'), before);
            testCase.verifyFalse(isfile('results.mat'));
        end

        function continuousTransportReferenceConvergesAcrossAllRetainedStudies(testCase)
            result = angularRepresentationStudy(plot=false, outputDirectory="", research=struct('study',struct('referencePoints',192,'dofs',[9, 17],'verbose',false)));
            result=result.Details;
            testCase.verifySize(result.values, [7, 5, 2, 192]);
            testCase.verifyTrue(all(isfinite(result.errL2), 'all'));
            testCase.verifyNumElements(result.caseNames, 7);
            testCase.verifyNumElements(result.configurationNames, 5);
            theta = result.theta;
            exact = 1+cos(pi*(0.25-cos(theta))).*cos(pi*(-0.15-sin(theta)));
            testCase.verifyEqual(result.exactValues(1, :), exact, 'AbsTol', 2e-15);

            % Product-to-sum plus the continuous integral of exp(i*r*cos(theta))
            % gives this exact mean, independently of quadrature/basis matrices.
            exactMean = 1+cos(pi*0.25)*cos(pi*(-0.15))*besselj(0, pi*sqrt(2));
            fine = reshape(result.values(1, 1, 2, :), 1, []);
            testCase.verifyEqual(mean(fine), exactMean, 'AbsTol', 2e-12);
            relativeError = norm(fine-exact)/norm(exact);
            testCase.verifyLessThan(relativeError, 2e-3);
            testCase.verifyLessThan(relativeError, result.errL2(1, 1, 1)/20);
            testCase.verifyEqual(relativeError, result.errL2(1, 1, 2), 'AbsTol', 2e-15);

            for index = 1:3
                width = [0.20, 0.10, 0.05];
                normalizer = width(index)*sqrt(2*pi)*erf(pi/(sqrt(2)*width(index)));
                % pi/6 is the seventeenth point on this independent reference grid.
                testCase.verifyEqual(result.exactValues(4+index, 17), ...
                    1/normalizer, 'RelTol', 2e-14);
                testCase.verifyEqual(sum(result.exactValues(4+index, :))*(2*pi/192), ...
                    1, 'AbsTol', 2e-12);
            end
        end

        function continuousStudiesDeclareAndUseTheirFiniteGaussianExtension(testCase)
            result=angularApproximationStudy(plot=false, research=struct('study',struct('referencePoints',48,'modalOrders',2,'nodalDofs',4,'hybridConfigurations',[2,4],'verbose',false)));
            result=result.Details;
            theta=result.theta;count=4;h=2*pi/count;
            nodes=mod(pi/6+(0:count-1)*h,2*pi);
            equilibrium=1/(2*pi);
            target=@(angle)equilibrium*(1+0.5*cos(angle)+0.3*cos(2*angle)+0.2*sin(angle));
            design=exp(-((nodes(:)-nodes)/h).^2);
            coefficients=design\target(nodes).';
            kernel=exp(-((nodes(:)-theta)/h).^2);
            expected=coefficients.'*kernel;
            actual=reshape(result.nodalValues(1,1,:),1,[]);
            testCase.verifyEqual(actual,expected,'AbsTol',3e-13);
            testCase.verifyGreaterThan(abs(actual(1)),1e-3); % theta=0 is off-node.
            testCase.verifyEqual(result.errNodal(1,1), ...
                norm(expected-target(theta))/norm(target(theta)),'AbsTol',3e-14);
            testCase.verifyEqual(result.representation.Kernel,'gaussian');
            testCase.verifyEqual(result.representation.NodalEpsilon,1/h,'AbsTol',2e-15);
            testCase.verifyEqual(result.representation.HybridEpsilon,1/h,'AbsTol',2e-15);
            testCase.verifyEqual(result.representation.Distance,'Euclidean chart difference; not wrapped');

            result=angularRepresentationStudy(plot=false, research=struct('study',struct('referencePoints',48,'dofs',3,'verbose',false)));

            result=result.Details;
            count=3;h=2*pi/count;nodes=mod(pi/6+(0:count-1)*h,2*pi);
            target=@(angle)1+cos(pi*(0.25-cos(angle))).*cos(pi*(-0.15-sin(angle)));
            design=exp(-((nodes(:)-nodes)/h).^2);
            coefficients=design\target(nodes).';
            expected=coefficients.'*exp(-((nodes(:)-result.theta)/h).^2);
            actual=reshape(result.values(1,5,1,:),1,[]);
            testCase.verifyEqual(actual,expected,'AbsTol',3e-12);
            testCase.verifyEqual(result.errL2(1,5,1), ...
                norm(expected-target(result.theta))/norm(target(result.theta)),'AbsTol',3e-14);
            testCase.verifyEqual(result.representation.NodalEpsilon(5,1),1/h,'AbsTol',2e-15);
            testCase.verifyFalse(result.representation.NodalDefined(1,1));
            testCase.verifyTrue(isnan(result.representation.NodalEpsilon(1,1)));
        end

        function gaussianPlotUsesNativeMicroEntropySamples(testCase)
            visible=get(groot,'DefaultFigureVisible');
            testCase.addTeardown(@()set(groot,'DefaultFigureVisible',visible));
            set(groot,'DefaultFigureVisible','off');
            before=findall(groot,'Type','figure');
            testCase.addTeardown(@()TestAngularStudies.deleteCreatedFigures(before));
            directory=tempname;
            % P0 samples at the four cell centers (+/-L/2,+/-L/2)
            % give rho=exp(-L^2/(4*sigma^2))/(2*pi*sigma^2)=1.
            % Thus the actual retained Gaussian preset is the constant E
            % in this discrete space; no callback override is introduced.
            sigma=0.1;L=2*sigma*sqrt(-log(2*pi*sigma^2));
            result=gaussianRadiationExample(plot=true,resolution=[2,2], ...
                domainLength=L,finalTime=.001,dt=.001,cfl=[],verbosity=0, ...
                reference=false,numeric=true,orders=1,velocityPairs=[0,4]);
            state=result.State;
            nodes=state.VDisc.Rhs.Projection.Nodes;
            distribution=state.distribution(state.XDisc.Element.Volume.Nodes,nodes);
            testCase.verifyEqual(distribution,repmat(1/(2*pi),4,4),'AbsTol',3e-14);
            lines=findall(groot,'Type','line','Tag','mdemat.radiation.nativeAngularEntropy');
            testCase.verifyNumElements(lines,1);
            testCase.verifyEqual(lines.XData,nodes,'AbsTol',2e-15);
            testCase.verifyEqual(lines.YData,zeros(size(nodes)),'AbsTol',2e-26);
            testCase.verifyEqual(lines.LineStyle,'none');
            testCase.verifyFalse(lines.UserData.ContinuousExtension);
            testCase.verifyFalse(isfolder(directory));
        end

        function controlledPlotsPreserveExistingFiguresAndOutputIsExplicit(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            visible = get(groot, 'DefaultFigureVisible');
            testCase.addTeardown(@() set(groot, 'DefaultFigureVisible', visible));
            set(groot, 'DefaultFigureVisible', 'off');
            original = findall(groot, 'Type', 'figure');
            testCase.addTeardown(@() TestAngularStudies.deleteCreatedFigures(original));
            sentinel = figure('Visible', 'off', 'Name', 'Caller figure');
            angularApproximationStudy(plot=true, outputDirectory="", research=struct('study',struct('referencePoints',24,'modalOrders',2,'nodalDofs',4,'hybridConfigurations',[2, 4],'verbose',false)));
            result = angularRepresentationStudy(plot=true, outputDirectory="", research=struct('study',struct('referencePoints',24,'dofs',3,'verbose',false)));
            result=result.Details;
            testCase.verifyTrue(isgraphics(sentinel));
            testCase.verifyEqual(get(sentinel, 'Name'), 'Caller figure');
            testCase.verifySize(result.meanL2, [5, 1]);
            testCase.verifyNumElements(findall(groot, 'Type', 'figure'), numel(original)+25);
            testCase.verifyFalse(isfile('results.mat'));

            disabledDirectory = fullfile(pwd, 'disabled-output');
            angularRepresentationStudy(plot=false, outputDirectory="", research=struct('study',struct('referencePoints',24,'dofs',3,'verbose',false)));
            testCase.verifyFalse(isfolder(disabledDirectory));

            directory = fullfile(pwd, 'explicit-output');
            saved = angularRepresentationStudy(plot=false, outputDirectory=directory, research=struct('study',struct('referencePoints',24,'dofs',3,'verbose',false)));
            contents = load(fullfile(directory, 'results.mat'), 'results');
            testCase.verifyEqual(contents.results, saved);
            [tables, manifest] = mdemat.utils.io.readTables(fullfile(directory, 'errors_manifest.json'));
            names = fieldnames(tables);
            first = tables.(names{1});
            testCase.verifyEqual(first.RelativeL2Error, reshape(saved.Details.errL2(1, 1, :), [], 1));
            testCase.verifyEqual(manifest.Metadata.Reference, ...
                'analytic transported angular profiles on a uniform S1 chart');
            testCase.verifyEqual(manifest.Metadata.Representation,saved.Details.representation);
            testCase.verifyError(@() angularRepresentationStudy(plot=false, outputDirectory=directory, research=struct('study',struct('referencePoints',24,'dofs',3,'verbose',false))), ...
                'MdeMat:AngularStudy:FileExists');
            testCase.verifyError(@() angularRepresentationStudy(plot=false, research=struct('study',struct('dofs',4))), ...
                'MdeMat:AngularStudy:InvalidDofs');
        end
    end

    methods (Static, Access = private)
        function deleteCreatedFigures(original)
            figures = findall(groot, 'Type', 'figure');
            delete(setdiff(figures, original));
        end
    end
end
