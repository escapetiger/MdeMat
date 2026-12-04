classdef TestHermiteForce < matlab.unittest.TestCase
    %TESTHERMITEFORCE Compare mode recursions against global block solves.
    methods (Test)
        function standardStagesSolveTheirFullTriangularSystem(testCase)
            [xSpace, vSpace, coefficients, multiplier] = ...
                TestHermiteForce.fixture();
            state = mdemat.application.plasma.HermiteState(xSpace, vSpace);
            state.Dofs.E = ones(xSpace.NGlobalDofs, 1);
            scheme = HermiteForceProbe(config=struct('epsilon',0.37,'T0',1.7));
            scheme.Multiplier = @(varargin) multiplier;
            methods = {'be', 'midpoint', 'sdirk2'};
            dt = 0.23;
            for i = 1:numel(methods)
                state.Dofs.D = coefficients;
                scheme.forceStep(state, dt, methods{i});
                expected = TestHermiteForce.blockSolve(coefficients, ...
                    multiplier/(0.37*sqrt(1.7)), zeros(size(coefficients)), ...
                    dt, methods{i});
                testCase.verifyEqual(state.Dofs.D, expected, ...
                    'AbsTol', 5e-13);
            end
        end

        function concreteResearchStageSurvivesTheActualPlasmaForcePath(testCase)
            [xSpace,vSpace,coefficients,multiplier]=TestHermiteForce.fixture();
            state=mdemat.application.plasma.HermiteState(xSpace,vSpace);
            state.Dofs.E=ones(xSpace.NGlobalDofs,1);state.Dofs.D=coefficients;
            scheme=HermiteForceProbe(config=struct('epsilon',.37,'T0',1.7));
            scheme.Multiplier=@(varargin)multiplier;
            method=HermiteForceMethodProbe(1);before=method.snapshot();h=.23;
            scheme.forceStep(state,h,method);
            L=kron(diag(sqrt(1:size(coefficients,2)-1),-1),multiplier/(.37*sqrt(1.7)));
            u=coefficients(:);expected=u;term=u;
            for k=1:4,term=(h/k)*(L*term);expected=expected+term;end
            testCase.verifyEqual(state.Dofs.D,reshape(expected,size(coefficients)),AbsTol=5e-13);
            testCase.verifyEqual(method.Calls,4);
            testCase.verifyEqual(method.snapshot(),before); % Candidate flow never accepts its owner.
        end

        function equilibriumStagesSolveTheirAffineSystem(testCase)
            [xSpace, vSpace, coefficients, multiplier] = ...
                TestHermiteForce.fixture();
            state = mdemat.application.plasma.ApHermiteState(xSpace, vSpace);
            ng = xSpace.NGlobalDofs;
            state.Dofs.Q = linspace(0.4, 1.2, ng).';
            state.Coefs.sqrtRhoInf = linspace(0.8, 1.1, ng).';
            equilibrium = zeros(size(coefficients));
            equilibrium(:, 1) = state.Coefs.sqrtRhoInf;
            scheme = ApHermiteForceProbe(config=struct('epsilon',0.29));
            scheme.MultAmb = @(varargin) multiplier;
            methods = {'be', 'sdirk2'};
            dt = 0.17;
            for i = 1:numel(methods)
                state.Dofs.D = coefficients;
                scheme.forceStep(state, dt, methods{i});
                expected = TestHermiteForce.blockSolve(coefficients, ...
                    multiplier/0.29, equilibrium, dt, methods{i});
                testCase.verifyEqual(state.Dofs.D, expected, ...
                    'AbsTol', 5e-13);
            end
            state.Dofs.D = equilibrium;
            scheme.forceStep(state, dt, 'be');
            testCase.verifyEqual(state.Dofs.D, equilibrium, 'AbsTol', 1e-14);
        end

        function nativeFieldsPreserveReplaceablePhysicalMultiplierStages(testCase)
            mesh=mdemat.common.geometry.boxMesh([0,1],2,type="unstructured",periodic=true,seed=3);
            element=mdemat.common.fem.lagrangeElement("interval",1,conformity="L2",nodeSet="gauss");
            space=mdemat.common.fem.Space(mesh,element);
            velocity=mdemat.common.spm.hermiteSpace(1,5);
            ng=space.NGlobalDofs;
            initial=reshape(sin(1:5*ng),ng,5);
            multiplier=diag(linspace(.2,.8,ng))+diag(ones(ng-1,1)/7,-1);
            physicalPoints=[.13,.68,.91,.05];electric=space.fit(@(X)1+X);
            for equilibriumScaled=[false,true]
                if equilibriumScaled
                    state=mdemat.application.plasma.ApHermiteState(space,velocity);
                    state.Dofs.Q=electric;state.Coefs.sqrtRhoInf=space.fit(1);
                    equilibrium=zeros(size(initial));equilibrium(:,1)=state.Coefs.sqrtRhoInf;
                    scheme=ApHermiteForceProbe(config=struct('epsilon',.29));
                    scheme.MultAmb=@(field)TestHermiteForce.checkedPhysicalMultiplier( ...
                        testCase,field,physicalPoints,1+physicalPoints,multiplier);
                    spatial=multiplier/.29;
                else
                    state=mdemat.application.plasma.HermiteState(space,velocity);
                    state.Dofs.E=electric;equilibrium=zeros(size(initial));
                    scheme=HermiteForceProbe(config=struct('epsilon',.37,'T0',1.7));
                    scheme.Multiplier=@(field)TestHermiteForce.checkedPhysicalMultiplier( ...
                        testCase,field,physicalPoints,1+physicalPoints,multiplier);
                    spatial=multiplier/(.37*sqrt(1.7));
                end
                for method={'be','midpoint','sdirk2'}
                    state.Dofs.D=initial;scheme.forceStep(state,.17,method{1});
                    expected=TestHermiteForce.blockSolve(initial,spatial,equilibrium,.17,method{1});
                    testCase.verifyEqual(state.Dofs.D,expected,'AbsTol',5e-13);
                end
            end
        end

        function nativeDefaultMultiplierRetainsCubicAndQuarticExactness(testCase)
            for degree=[3,4]
                mesh=mdemat.common.geometry.boxMesh([0,1],2,type="unstructured",periodic=true,seed=3);
                element=mdemat.common.fem.lagrangeElement("interval",degree,conformity="L2",nodeSet="gauss");
                space=mdemat.common.fem.Space(mesh,element);
                velocity=mdemat.common.spm.hermiteSpace(1,5);
                state=mdemat.application.plasma.HermiteState(space,velocity);
                config=struct('epsilon',.37,'T0',1,'dt',.01,'cfl',[],'nh',5);
                config.ic=@(X,nh)[ones(1,size(X,2));zeros(nh-1,size(X,2))];
                scheme=HermiteForceProbe(config=config);scheme.initialize(state);
                coefficient=@(X)1+X.^degree;
                multiplier=scheme.Multiplier(coefficient);
                mass=mdemat.common.fem.assembleMass(space,quadratureDegree=3*degree+4);
                weighted=mdemat.common.fem.assembleMass(space,coefficient=coefficient, ...
                    quadratureDegree=3*degree+4);
                polynomial=space.fit(@(X)X.^degree);
                % Independent analytic integral of (1+x^p)*x^(2p).
                moment=polynomial.'*mass*(multiplier*polynomial);
                testCase.verifyEqual(moment,1/(2*degree+1)+1/(3*degree+1),'AbsTol',5e-13);
                ng=space.NGlobalDofs;initial=reshape(sin(1:5*ng),ng,5);
                state.Dofs.E=space.fit(coefficient);state.Dofs.D=initial;
                scheme.forceStep(state,.17,'be');
                expected=TestHermiteForce.blockSolve(initial,(mass\weighted)/.37, ...
                    zeros(size(initial)),.17,'be');
                testCase.verifyEqual(state.Dofs.D,expected,'AbsTol',5e-13);
            end
        end

        function equilibriumGaugeUsesPhysicalWeightedIntegral(testCase)
            mesh = mdemat.data.mesh.Grid({[0, 0.12, 0.6, 1]});
            element = mdemat.common.fem.orthotopeExpansion(1, 1, representation="nodal");
            space = mdemat.common.fem.Space(mesh, element);
            velocity =  ...
                mdemat.common.spm.hermiteSpace(1, 5);
            state = mdemat.application.plasma.ApHermiteState(space, velocity);
            scheme = ApHermiteForceProbe(config=struct( ...
                'sqrtRhoInf',@(x) 1+0.2*cos(2*pi*x(1,:))));
            scheme.MultAmb = @(varargin) mdemat.common.fem.multiplicationMatrix(space,varargin{:});
            scheme.SrcAmb = @(varargin) mdemat.common.fem.projectField(space,varargin{:});
            [constant, weights] = scheme.gaugeWeights(state);
            coefficients = sin((1:space.NGlobalDofs).');
            nodes = element.Volume.Nodes;
            physical = mesh.collocate(nodes);
            weighted = space.eval(nodes, coefficients) ...
                ./ scheme.Config.sqrtRhoInf(physical).';
            local = element.Volume.Weights ...
                * reshape(weighted, element.Volume.NPoints, []);
            determinants = mesh.computeElementJacobianDeterminants();
            expected = local*determinants(:);
            testCase.verifyEqual(weights.'*coefficients, expected, 'AbsTol', 1e-12);
            testCase.verifyEqual(space.eval(nodes, constant), ...
                ones(size(weighted)), 'AbsTol', 1e-12);
        end

        function vlasovPoissonMatchesPositiveLaplacian(testCase)
            mesh = mdemat.data.mesh.Grid({[0, 0.12, 0.6, 1]});
            element = mdemat.common.fem.orthotopeExpansion(1, 1, representation="nodal");
            space = mdemat.common.fem.Space(mesh, element);
            velocity =  ...
                mdemat.common.spm.hermiteSpace(1, 5);
            % This zero-mean affine field is represented/integrated exactly
            % by P1 on the nonuniform mesh. Its periodic endpoint jump is
            % admissible L2 forcing; no smoothness/convergence claim is made.
            force = @(x) 0.1*(x(1,:)-0.5);
            source = @(varargin) mdemat.common.fem.projectField(space,varargin{:});
            forcing = source(force);
            testCase.verifyEqual(space.integrationWeights().'*forcing,0,'AbsTol',2e-15);
            penalty = {'all', 'right'; 'left', ''};
            config = struct('epsilon', 0.4, 'tau0', 2, ...
                'nh', 5, 'xPenaltyType', {penalty});
            config.ic = @(x, nh) [1+force(x); zeros(nh-1, size(x, 2))];
            kinetic = mdemat.application.plasma.HermiteState(space, velocity);
            scheme = mdemat.application.plasma.DghsScheme(config=config);
            scheme.initialize(kinetic);
            poisson = mdemat.application.elliptic.LdgScheme(config= ...
                struct('force', force, 'xPenaltyType', {penalty}));
            potential = mdemat.custom.execution.SpatialState(space);
            poisson.initialize(potential);
            poisson.step(potential);
            testCase.verifyEqual(kinetic.Dofs.P, potential.Dofs.U, 'AbsTol', 1e-11);
            testCase.verifyEqual(kinetic.Dofs.E, -potential.Dofs.Q, 'AbsTol', 1e-11);
            nodes = element.Volume.Nodes;
            local = element.Volume.Weights ...
                * reshape(space.eval(nodes, kinetic.Dofs.P), ...
                element.Volume.NPoints, []);
            determinants = mesh.computeElementJacobianDeterminants();
            testCase.verifyEqual(local*determinants(:), 0, 'AbsTol', 1e-12);
        end
    end

    methods (Static, Access = private)
        function matrix=checkedPhysicalMultiplier(testCase,field,points,expected,matrix)
            testCase.verifyClass(field,'function_handle');
            testCase.verifyEqual(field(points),expected,'AbsTol',5e-13);
        end

        function [xSpace, vSpace, coefficients, multiplier] = fixture()
            mesh = mdemat.data.mesh.Grid.uniform([0, 1], 2);
            element = mdemat.common.fem.orthotopeExpansion(1, 0, representation="nodal");
            xSpace = mdemat.common.fem.Space(mesh, element);
            hermite = mdemat.common.spm.hermiteSpace(1, 5);
            vSpace = hermite;
            ng = xSpace.NGlobalDofs;
            coefficients = reshape(sin(1:5*ng), ng, 5);
            multiplier = diag(linspace(0.2, 0.8, ng)) ...
                + diag(ones(ng-1, 1)/7, -1);
        end

        function expected = blockSolve(initial, spatial, equilibrium, dt, method)
            nh = size(initial, 2);
            lower = diag(sqrt(1:nh-1), -1);
            generator = kron(lower, spatial);
            identity = eye(numel(initial));
            u = initial(:);
            e = equilibrium(:);
            switch method
                case 'be'
                    u = (identity-dt*generator) \ (u-dt*generator*e);
                case 'midpoint'
                    u = (identity-dt*generator/2) ...
                        \ ((identity+dt*generator/2)*u-dt*generator*e);
                case 'sdirk2'
                    gamma = 1-sqrt(2)/2;
                    stageMatrix = identity-gamma*dt*generator;
                    first = stageMatrix \ (u-gamma*dt*generator*e);
                    slope = generator*(first-e);
                    second = stageMatrix ...
                        \ (u+(1-gamma)*dt*slope-gamma*dt*generator*e);
                    u = u+dt*((1-gamma)*slope+gamma*generator*(second-e));
            end
            expected = reshape(u, size(initial));
        end
    end
end
