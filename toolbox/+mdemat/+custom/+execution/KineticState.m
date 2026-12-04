classdef KineticState < mdemat.custom.execution.SpatialState
    % KINETICSTATE State class with spatial and velocity discretizations.
    %
    %   KineticState extends SpatialState by adding velocity discretization
    %   information for kinetic equations such as Boltzmann, Vlasov, or
    %   other velocity-dependent partial differential equations.
    %
    % See also:
    %   mdemat.custom.execution.SpatialState, mdemat.custom.execution.State

    properties
        VDisc % Velocity discretization
    end

    methods
        function obj = KineticState(xDisc, vDisc)
            % KINETICSTATE Construct an instance of KineticState.
            %
            %   obj = KineticState(xDisc, vDisc) creates a kinetic solution
            %   state object with the specified spatial and velocity
            %   discretizations @a xDisc and @a vDisc.

            arguments
                xDisc (1,1) {mustBeA(xDisc,{'mdemat.data.mesh.Mesh','mdemat.common.fem.Space'})}
                vDisc (1, 1) {mustBeA(vDisc, { ...
                    'mdemat.common.spm.SpectralSpace', ...
                    'mdemat.custom.kinetic.AngularSampleSpace', ...
                    'mdemat.custom.kinetic.WeightedSumSpace', ...
                    'mdemat.custom.kinetic.ScaledAffineSpace'})}
            end

            obj@mdemat.custom.execution.SpatialState(xDisc);

            obj.VDisc = vDisc;
        end

        function set.VDisc(obj,value)
            assert(isscalar(value) && (isa(value,'mdemat.common.spm.SpectralSpace') || isa(value,'mdemat.custom.kinetic.AngularSampleSpace') || isa(value,'mdemat.custom.kinetic.WeightedSumSpace') || isa(value,'mdemat.custom.kinetic.ScaledAffineSpace')), ...
                'mdemat:fem:InvalidVDisc', 'Supply one compatible VDisc representation.');
            obj.VDisc=value;
        end

        function newObj = refine(obj, nLevels)
            % REFINE Create refined kinetic state.
            %
            %   newObj = refine(obj, nLevels) creates a refined kinetic
            %   state by refining only the spatial discretization while
            %   keeping the velocity discretization unchanged.

            arguments
                obj mdemat.custom.execution.KineticState
                nLevels (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative,mustBeInteger}
            end

            if isa(obj.XDisc,'mdemat.data.mesh.Mesh')
                newXDisc=mdemat.common.geometry.refineMesh(obj.XDisc,nLevels);
            else
                newXDisc=obj.XDisc.refine(nLevels);
            end

            newObj=obj.copy();newObj.XDisc=newXDisc;newObj.clearNumericData();
        end

        function description = describe(obj)
            %DESCRIBE Add velocity representation size without owning output policy.
            description = describe@mdemat.custom.execution.SpatialState(obj);
            description.VelocityDofs = obj.VDisc.NDofs;
        end

        function record = snapshot(obj, options)
            %SNAPSHOT Preserve both explicit spatial and velocity descriptions.
            arguments
                obj mdemat.custom.execution.KineticState
                options.omitCallbacks (1, 1) logical = false
            end
            if ~isscalar(obj.VDisc) || ~(isa(obj.VDisc, 'mdemat.common.spm.SpectralSpace') || ...
                    isa(obj.VDisc,'mdemat.custom.kinetic.AngularSampleSpace') || ...
                    isa(obj.VDisc, 'mdemat.custom.kinetic.WeightedSumSpace') || ...
                    isa(obj.VDisc, 'mdemat.custom.kinetic.ScaledAffineSpace'))
                error('mdemat:persistence:InvalidState', 'Kinetic state requires one supported velocity space.');
            end
            description = mdemat.custom.execution.State.describeRepresentation(obj.VDisc);
            record = snapshot@mdemat.custom.execution.SpatialState(obj, ...
                omitCallbacks=options.omitCallbacks);
            record.kind = 'kinetic';
            record.spaces.v = description;
        end

    end

    methods (Static)
        function obj = load(filename, options)
            %LOAD Reconstruct a kinetic state without opaque MATLAB objects.
            arguments
                filename {mustBeTextScalar}
                options.callbacks (1, 1) struct = struct()
            end
            record = mdemat.utils.io.readRecord(filename);
            obj = mdemat.custom.execution.KineticState.fromRecord(record, callbacks=options.callbacks);
        end

        function obj = fromRecord(record, options)
            arguments
                record (1, 1) struct
                options.callbacks (1, 1) struct = struct()
            end
            record = mdemat.custom.execution.State.validateRecord(record, 'kinetic');
            record = mdemat.custom.execution.State.bindCallbacks(record, options.callbacks);
            if ~isempty(fieldnames(record.parameters))
                error('mdemat:persistence:InvalidState', 'Kinetic state has no additional parameters.');
            end
            [xDisc, vDisc] = mdemat.custom.execution.SpatialState.restoreSpaces(record, true);
            obj = mdemat.custom.execution.KineticState(xDisc, vDisc);
            obj.restoreRecordData(record);
            obj.validateRecordData();
        end
    end
end
