classdef SpatialState < mdemat.custom.execution.State
    % SPATIALSTATE State class with spatial discretization.
    %
    %   SpatialState extends State by adding spatial discretization
    %   information for spatial partial differential equations.
    %
    % See also:
    %   mdemat.custom.execution.State, mdemat.custom.execution.KineticState

    properties
        XDisc   % Spatial discretization
    end
    
    properties (Dependent)
        nXDims % Number of spatial dimensions
    end

    methods
        function obj = SpatialState(xDisc)
            % SPATIALSTATE Construct an instance of SpatialState.
            %
            %   obj = SpatialState(xDisc) creates a spatial solution state
            %   object with the specified spatial discretization @a xDisc.

            arguments
                xDisc (1,1) {mustBeA(xDisc,{'mdemat.data.mesh.Mesh','mdemat.common.fem.Space'})}
            end

            obj@mdemat.custom.execution.State();
            obj.XDisc = xDisc;
        end

        function set.XDisc(obj,value)
            assert(isscalar(value) && (isa(value,'mdemat.data.mesh.Mesh') || isa(value,'mdemat.common.fem.Space')), ...
                'mdemat:fem:InvalidXDisc', 'Supply one compatible XDisc representation.');
            obj.XDisc=value;
        end

        function n = get.nXDims(obj)
            % GET.nXDims Get number of spatial dimensions.

            n = obj.XDisc.NDims;
        end

        function layout = coefficientLayout(obj, names)
            %COEFFICIENTLAYOUT Describe explicitly selected coefficient blocks.
            arguments
                obj mdemat.custom.execution.SpatialState
                names string
            end
            if ~all(isfield(obj.Dofs, cellstr(names)))
                error('mdemat:state:InvalidHistory', 'Every selected coefficient block must exist.');
            end
            shapes = arrayfun(@(name) size(obj.Dofs.(name)), names, UniformOutput=false);
            layout = mdemat.data.index.blockLayout(names, shapes);
        end

        function dofs = historyDofs(obj, packed, layout)
            %HISTORYDOFS Decode an explicitly ordered coefficient vector.
            %   Layout comes from coefficientLayout(NAMES). Struct field order
            %   is not an evolution contract, and derived fields are excluded.
            arguments
                obj mdemat.custom.execution.SpatialState
                packed {mustBeNumeric}
                layout (1, 1) struct
            end
            if ~isequal(sort(fieldnames(layout)), {'Names'; 'Shapes'})
                error('mdemat:state:InvalidHistory', 'Supply a blockLayout value.');
            end
            layout = mdemat.data.index.blockLayout(layout.Names, layout.Shapes);
            if ~all(isfield(obj.Dofs, cellstr(layout.Names)))
                error('mdemat:state:InvalidHistory', 'Selected fields must exist in this state.');
            end
            expected = obj.coefficientLayout(layout.Names);
            if ~isequal(expected, layout)
                error('mdemat:state:InvalidHistory', 'Selected block shapes have changed.');
            end
            dofs = struct();
            offset = 0;
            for k = 1:numel(layout.Names)
                count = prod(layout.Shapes{k});
                if offset + count > numel(packed)
                    error('mdemat:state:InvalidHistory', 'Packed history is shorter than its layout.');
                end
                dofs.(layout.Names(k)) = reshape(packed(offset+(1:count)), layout.Shapes{k});
                offset = offset + count;
            end
            if offset ~= numel(packed)
                error('mdemat:state:InvalidHistory', ...
                    'Packed history must contain exactly the selected coefficient blocks.');
            end
        end

        function newObj = refine(obj, nLevels)
            % REFINE Create refined spatial state.
            %
            %   newObj = refine(obj, nLevels) creates a refined spatial
            %   state with @a nLevels refinement levels.

            arguments
                obj mdemat.custom.execution.SpatialState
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
            %DESCRIBE Add spatial identity to the ordinary workspace description.
            description = describe@mdemat.custom.execution.State(obj);
            if isa(obj.XDisc,'mdemat.data.mesh.Mesh')
                description.MeshElements=obj.XDisc.NElements;
            else
                description.MeshElements=obj.XDisc.Mesh.NElements;
            end
            description.SpatialDimensions = obj.XDisc.NDims;
        end

        function record = snapshot(obj, options)
            %SNAPSHOT Include the current spatial representation without caches.
            arguments
                obj mdemat.custom.execution.SpatialState
                options.omitCallbacks (1, 1) logical = false
            end
            % Validate representation descriptors before reading derived DOF
            % counts, so unsupported user objects fail at the public boundary.
            if ~isscalar(obj.XDisc) || ~(isa(obj.XDisc,'mdemat.data.mesh.Mesh') || isa(obj.XDisc,'mdemat.common.fem.Space'))
                error('mdemat:persistence:InvalidState', 'Spatial state requires one mesh or discontinuous space.');
            end
            description = mdemat.custom.execution.State.describeRepresentation(obj.XDisc);
            record = snapshot@mdemat.custom.execution.State(obj, ...
                omitCallbacks=options.omitCallbacks);
            record.kind = 'spatial';
            record.spaces.x = description;
        end

    end

    methods (Static)
        function obj = load(filename, options)
            %LOAD Read a data-only spatial state with explicit callback binding.
            arguments
                filename {mustBeTextScalar}
                options.callbacks (1, 1) struct = struct()
            end
            record = mdemat.utils.io.readRecord(filename);
            obj = mdemat.custom.execution.SpatialState.fromRecord(record, callbacks=options.callbacks);
        end

        function obj = fromRecord(record, options)
            arguments
                record (1, 1) struct
                options.callbacks (1, 1) struct = struct()
            end
            record = mdemat.custom.execution.State.validateRecord(record, 'spatial');
            record = mdemat.custom.execution.State.bindCallbacks(record, options.callbacks);
            if ~isempty(fieldnames(record.parameters))
                error('mdemat:persistence:InvalidState', 'Spatial state has no additional parameters.');
            end
            xDisc = mdemat.custom.execution.SpatialState.restoreSpaces(record, false);
            obj = mdemat.custom.execution.SpatialState(xDisc);
            obj.restoreRecordData(record);
            obj.validateRecordData();
        end
    end

    methods (Access = protected)
        function validateRecordData(obj)
            validateRecordData@mdemat.custom.execution.State(obj);
            if ~isscalar(obj.XDisc) || ~(isa(obj.XDisc,'mdemat.data.mesh.Mesh') || isa(obj.XDisc,'mdemat.common.fem.Space'))
                error('mdemat:persistence:InvalidState', 'Spatial state requires one mesh or discontinuous space.');
            end
            if isa(obj.XDisc, 'mdemat.common.fem.Space')
                fields = struct2cell(obj.Dofs);
                if ~all(cellfun(@(x) isempty(x) || size(x, 1) == obj.XDisc.NGlobalDofs, fields))
                    error('mdemat:persistence:InvalidState', ...
                        'Spatial coefficient rows must follow the local-then-element DOF order.');
                end
            end
        end
    end

    methods (Static, Access = protected)
        function [xDisc, vDisc] = restoreSpaces(record, velocity)
            expected = {'x'};
            if velocity, expected{end+1} = 'v'; end
            if ~isequal(sort(fieldnames(record.spaces)), sort(expected(:)))
                error('mdemat:persistence:InvalidState', 'State space fields do not match its kind.');
            end
            xDisc = mdemat.custom.execution.State.restoreRepresentation(record.spaces.x);
            vDisc = [];
            if velocity, vDisc = mdemat.custom.execution.State.restoreRepresentation(record.spaces.v); end
            if isa(xDisc, 'mdemat.common.fem.Space')
                data = struct2cell(record.dofs);
                valid = cellfun(@(value) isempty(value) || ...
                    size(value, 1) == xDisc.NGlobalDofs, data);
                if ~all(valid)
                    error('mdemat:persistence:InvalidState', ...
                        'Spatial DOF rows must follow the reconstructed local-then-element packing.');
                end
            end
        end
    end
end
