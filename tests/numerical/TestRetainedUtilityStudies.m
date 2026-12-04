classdef TestRetainedUtilityStudies < matlab.unittest.TestCase
    properties (TestParameter)
        entry = {'ode/protheroRobinsonExample', 'ode/heatEquationExample', ...
            'ode/protheroRobinsonConvergenceStudy', 'ode/vanDerPolExample', ...
            'ode/stabilityRegionExample', 'ode/stageInheritanceExample', ...
            'geometry/graphVisualizationExample', ...
            'geometry/separableGraphExample', 'geometry/triangulationExample', ...
            'geometry/distMeshExample'}
    end

    methods (Test)
        function actualRetainedEntryExecutesItsNumericsAndRendering(testCase, entry)
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            source = migratedEntrySource(root,entry);
            [folder, name] = fileparts(source);
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers')));
            factory = str2func(name);
            testCase.assertEqual(which(name), [source, '.m']);
            visible = get(groot, 'DefaultFigureVisible');
            testCase.addTeardown(@() set(groot, 'DefaultFigureVisible', visible));
            set(groot, 'DefaultFigureVisible', 'off');
            original = findall(groot, 'Type', 'figure');
            testCase.addTeardown(@() TestRetainedUtilityStudies.deleteCreatedFigures(original));
            randomState = rng;
            if startsWith(entry, 'ode/')
                if ismember(string(name),["stabilityRegionExample","stageInheritanceExample"])
                    result=factory(smoke=true,plot=false);
                else
                    args=namedargs2cell(exampleTestOptions(string(name)));
                    result=factory(args{:});
                end
                testCase.verifyEqual(findall(groot, 'Type', 'figure'), original);
            else
                sentinel = figure('Visible', 'off', 'Name', 'Caller figure');
                result = factory(plot=true);
                testCase.verifyTrue(isgraphics(sentinel));
                testCase.verifyEqual(get(sentinel, 'Name'), 'Caller figure');
                testCase.verifyGreaterThan(numel(findall(groot, 'Type', 'figure')), ...
                    numel(original)+1);
            end
            testCase.verifyEqual(result.Version, '1.0.0');
            result=result.Details;
            testCase.verifyEqual(rng, randomState);
            switch name
                case 'protheroRobinsonExample'
                    testCase.verifyGreaterThan(numel(result.names), 15);
                    testCase.verifyTrue(all(isfinite(result.finalErrors)));
                    testCase.verifyLessThan(max(result.finalErrors), 0.1);
                    testCase.verifyEqual(cellfun(@(t) t(end), result.times), ...
                        result.finalTime*ones(size(result.times)), 'AbsTol', 1e-14);
                case 'heatEquationExample'
                    error = max(abs(result.solutions-result.semiDiscreteExact.'), [], 2);
                    testCase.verifyLessThan(max(error), 1e-3);
                    testCase.verifyEqual(result.x, (1:8).'/9, 'AbsTol', 1e-15);
                case 'protheroRobinsonConvergenceStudy'
                    testCase.verifyTrue(all(cellfun(@(x) all(isfinite(x)), result.errors)));
                    index = find(strcmp(result.names, 'Be'));
                    testCase.verifyGreaterThan(result.observedOrders(index), 0.8);
                    testCase.verifyLessThan(result.observedOrders(index), 1.2);
                case 'vanDerPolExample'
                    derivative = @(t, u) [u(2); result.mu*(1-u(1)^2)*u(2)-u(1)];
                    [~, reference] = ode45(derivative, [0, result.finalTime], [2; 0], ...
                        odeset('RelTol', 1e-11, 'AbsTol', 1e-13));
                    for index = 1:numel(result.solutions)
                        testCase.verifyTrue(all(isfinite(result.solutions{index}), 'all'));
                        testCase.verifyLessThan(norm(result.solutions{index}(:, end) ...
                            -reference(end, :).', Inf), 1e-2);
                    end
                case 'stabilityRegionExample'
                    column = find(abs(result.z+5) < eps, 1);
                    testCase.assertNotEmpty(column);
                    names = {'Be', 'Fe', 'Exrk4', 'Bdf2'};
                    expected = [1/6, -4, 1-5+25/2-125/6+625/24, 1/sqrt(13)];
                    for index = 1:numel(names)
                        method = find(strcmp(result.names, names{index}));
                        testCase.verifyEqual(result.amplification{method}(column), ...
                            expected(index), 'AbsTol', 2e-12);
                    end
                    rk = find(strcmp(result.testNames, 'Exrk4'));
                    testCase.verifyEqual(result.solutions(rk, :), ...
                        expected(3).^(0:2), 'AbsTol', 2e-11);
                case 'stageInheritanceExample'
                    h = result.stepSize;
                    testCase.verifyEqual(result.basic, (1+h*sin(h))/(1-result.lambda*h), ...
                        'AbsTol', 2e-14);
                    testCase.verifyEqual(result.custom, result.basic, 'AbsTol', 2e-14);
                    testCase.verifyEqual(result.values(3, :), ...
                        1+result.lambda*result.timeSteps, 'AbsTol', 2e-14);
                case 'graphVisualizationExample'
                    testCase.verifyEqual(result.basic.NVertices, 6);
                    testCase.verifyEqual(result.basic.NEdges, 5);
                    testCase.verifyEqual(result.cube.NVertices, 8);
                    testCase.verifyEqual(result.cube.NEdges, 12);
                    testCase.verifyEqual(vecnorm(result.sphere.Vertices, 2, 2), ...
                        ones(result.sphere.NVertices, 1), 'AbsTol', 2e-14);
                case 'separableGraphExample'
                    full = result.grid.full();
                    testCase.verifyEqual(full.NVertices, prod(result.grid.NVertices));
                    testCase.verifyEqual(full.NEdges, result.grid.NTotalEdges);
                    testCase.verifyEqual(result.projected.NDims, 4);
                    testCase.verifyLessThan(result.separableVerticesBytes, result.fullVerticesBytes);
                case 'triangulationExample'
                    testCase.verifyEqual(result.mesh.NElements, 32);
                    testCase.verifyEqual(result.physicalArea, 1, 'AbsTol', 2e-14);
                    testCase.verifyEqual(nnz(result.mesh.FaceToFaceTable), 16);
                case 'distMeshExample'
                    testCase.verifyEqual(result.refined.NElements, 4*result.mesh.NElements);
                    testCase.verifyLessThan(abs(result.physicalArea-pi), 0.03);
                    testCase.verifyGreaterThan(result.quality.minQuality, 0.2);
            end
        end
    end

    methods (Static, Access = private)
        function deleteCreatedFigures(original)
            figures = findall(groot, 'Type', 'figure');
            delete(setdiff(figures, original));
        end
    end
end

function source=migratedEntrySource(root,entry)
[family,name]=fileparts(entry);
if strcmp(name,'heatEquationExample')
    source=fullfile(root,'toolbox','examples','parabolic',name);
elseif ismember(string(name),["stageInheritanceExample","stabilityRegionExample"])
    source=fullfile(root,'tests','helpers','methodDemos','ode',name);
elseif strcmp(family,'geometry')
    source=fullfile(root,'tests','helpers','methodDemos','geometry',name);
else
    source=fullfile(root,'toolbox','examples',family,name);
end
end
