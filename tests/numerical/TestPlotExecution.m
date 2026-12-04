classdef TestPlotExecution < matlab.unittest.TestCase
    % Exercise sampling, controller lifetimes and real native graphics together.
    properties (TestParameter)
        family = {'elliptic','hyperbolic','parabolic','radiation','ap','dghs'}
    end
    methods (Test)
        function phaseSpaceFacesKeepBothDiscontinuousCellTraces(testCase)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,2],2), ...
                mdemat.common.fem.orthotopeExpansion(1,1,representation="nodal"));
            velocity=mdemat.common.spm.hermiteSpace(1,3,temperature=1);
            state=mdemat.application.plasma.HermiteState(space,velocity);
            coefficients=zeros(space.NGlobalDofs,velocity.NDofs);
            coefficients(space.dofIndices(1),1)=1;coefficients(space.dofIndices(2),1)=3;
            state.setDof('D',coefficients);
            plan=mdemat.common.fem.interiorSamplingPlan(space,2,closedCells=true);
            fields=mdemat.application.plasma.plotDistribution(state,plan,struct('F',1),[-3,3]);
            view=fields.F;testCase.verifyFalse(isfield(view,'Axes'));
            testCase.verifySize(view.Coordinates,[2,4*512]);
            testCase.verifySize(view.Connectivity,[2*511,4]);
            amplitude=ones(1,size(view.Values,2));amplitude(view.ElementIds==2)=3;
            testCase.verifyEqual(view.Values,amplitude.*exp(-view.Coordinates(2,:).^2/2)/sqrt(2*pi),'AbsTol',2e-13);
            % Each velocity layer retains two distinct physical traces at x=1.
            interface=find(view.Coordinates(1,:)==1);testCase.verifyNumElements(interface,2*512);
            testCase.verifyEqual(sort(view.ElementIds(interface(1:2))),[1,2]);
            faces=view.Connectivity;faceElements=view.ElementIds(faces);
            testCase.verifyTrue(all(faceElements==faceElements(:,1),'all'));
            span=reshape(view.Coordinates(1,faces),size(faces));
            testCase.verifyEqual(max(span,[],2)-min(span,[],2),ones(size(faces,1),1),'AbsTol',2e-15);
            % The original strictly monotone tensor contract remains available.
            interior=mdemat.common.fem.interiorSamplingPlan(space,2);
            tensor=mdemat.application.plasma.plotDistribution(state,interior,struct('F',1),[-3,3]);
            testCase.verifyTrue(isfield(tensor.F,'Axes'));
            testCase.verifyTrue(all(diff(tensor.F.Axes{1})>0));
        end
        function everyFamilyRendersItsActualFields(testCase,family)
            before = findall(groot,'Type','figure');
            session = mdemat.utils.visual.Visualizer(visible="off");
            testCase.addTeardown(@() session.finalize(force=true));
            space = mdemat.common.fem.Space( ...
                mdemat.data.mesh.Grid.uniform([0,2*pi],3), ...
                mdemat.common.fem.orthotopeExpansion(1, 1, representation="nodal"));
            config = struct('ic',@(x) ones(1,size(x,2)), ...
                'dt',0.001,'cfl',[],'tFinal',0.002);
            mode = '1d'; field = 'U';
            switch family
                case 'elliptic'
                    config = struct('bc',@(x) ones(1,size(x,2)), ...
                        'force',@(x) zeros(1,size(x,2)));
                    scheme = mdemat.application.elliptic.PdgScheme(config=config);
                    state = mdemat.custom.execution.SpatialState(space);
                case 'hyperbolic'
                    config.advection = 1;
                    scheme = mdemat.application.hyperbolic.UwdgScheme(config=config);
                    state = mdemat.custom.execution.SpatialState(space);
                case 'parabolic'
                    config.diffusion = 1;
                    scheme = mdemat.application.parabolic.LdgScheme(config=config);
                    state = mdemat.custom.execution.SpatialState(space);
                case 'radiation'
                    velocity = mdemat.custom.kinetic.WeightedSumSpace( ...
                         ...
                        mdemat.common.spm.angularSpace(1,1,reduction='topology'), ...
                         ...
                        mdemat.custom.kinetic.angularSamples(1,2,reduction='topology'));
                    problem = mdemat.application.radiation.problem(space,velocity,1,0.002,0.001);
                    [result,scheme] = mdemat.application.radiation.solve(problem);
                    state = result.state; field = 'F';
                otherwise
                    velocity =  ...
                        mdemat.common.spm.hermiteSpace(1,3,temperature=1);
                    initial = @(x,nh) [ones(1,size(x,2));zeros(nh-1,size(x,2))];
                    problem = mdemat.application.plasma.problem(space,velocity,initial, ...
                        0.002,0.001,method=family,config=struct('vBBox',[-3,3]));
                    [result,scheme] = mdemat.application.plasma.solve(problem);
                    state = result.state; field = 'F'; mode = '2d';
            end
            scheme.setObserver('visualizer',session);
            scheme.setObservation('plot',struct('PointsPerDimension',2, ...
                'Components',struct(field,1),'Modes',{{mode}},'Times',[], ...
                'DatasetTypes',struct('NUMERIC','numeric')));
            state = scheme.run(state);
            testCase.verifyNotEmpty(fieldnames(session.FigureHandles));
            testCase.verifyTrue(session.IsEnabled);
            sampled = mdemat.custom.execution.sampleObservation(scheme,state,[]);
            values = sampled.NUMERIC.Data.(field).Values;
            testCase.verifyTrue(all(isfinite(values),'all'));
            if ~ismember(family,{'ap','dghs'})
                testCase.verifyEqual(values,ones(size(values)),'AbsTol',2e-10);
            else
                view = sampled.NUMERIC.Data.F;
                if isfield(view,'Axes'),[~,v]=ndgrid(view.Axes{:});v=v(:).';
                else,v=view.Coordinates(2,:);end
                testCase.verifyEqual(values,exp(-v.^2/2)/sqrt(2*pi),'AbsTol',2e-10);
            end
            session.finalize(force=true);
            testCase.verifyEqual(findall(groot,'Type','figure'),before);
        end
    end
end
