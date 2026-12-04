classdef (Abstract) Mesh < handle
    % MESH Thin interface for immutable mesh geometry and concrete mappings.
    %   Concrete meshes own their coordinates/topology and private caches.
    %   Omitted element selections mean all; explicit [] means no elements.
    %   Jacobians have physical-coordinate rows and reference-coordinate
    %   columns: grad_x u = J^(-T)*grad_reference u.
    properties (Access = private)
        TopologyCache = []
    end
    methods (Abstract)
        graph = graphify(obj)
        y = collocate(obj, x, elementIds)
        h = computeMeasure(obj)
        j = computeElementJacobians(obj, elementIds)
        j = computeElementInverseJacobians(obj, elementIds)
        d = computeElementJacobianDeterminants(obj, elementIds)
        d = computeFaceJacobianDeterminants(obj, elementIds, localFace)
        n = computeOutwardNormals(obj, elementIds, localFace)
    end
    methods

        function topology = topology(obj)
            %TOPOLOGY Canonical vertex-defined geometric entities, lazily built.
            % Periodic constraints are separate from physical connectivity.
            if isempty(obj.TopologyCache)
                obj.TopologyCache=mdemat.data.mesh.cellTopology(obj);
            end
            topology=obj.TopologyCache;
        end

        function type = cellType(obj)
            %CELLTYPE Geometric reference-cell name, independent of FE family.
            topology=obj.topology();type=topology.CellType;
        end

        function vertices = cellVertices(obj, ids)
            %CELLVERTICES Global vertex IDs, one row per selected cell.
            if nargin<2,ids=(1:obj.NElements).';end
            ids=obj.elementSelection(ids);topology=obj.topology();
            vertices=topology.Cells(ids,:);
        end

        function [entities, incidence] = entityTopology(obj, dimension, ids)
            %ENTITYTOPOLOGY Canonical entities and selected-cell incidence.
            if nargin<3,ids=(1:obj.NElements).';end
            assert(isscalar(dimension)&&isfinite(dimension)&&dimension==fix(dimension)&& ...
                dimension>=0&&dimension<=obj.NDims,'mdemat:mesh:EntityDimension','Invalid entity dimension.');
            ids=obj.elementSelection(ids);topology=obj.topology();
            entities=topology.Entities{dimension+1};incidence=topology.CellEntities{dimension+1}(ids,:);
        end

        function facets = facetIncidence(obj, ids)
            %FACETINCIDENCE Both owners and local reference-face IDs.
            topology=obj.topology();facets=topology.Facets;
            if nargin<2,return;end
            assert(isnumeric(ids)&&all(isfinite(ids))&&all(ids==fix(ids))&& ...
                all(ids>=1&ids<=size(facets.Cells,1)),'mdemat:mesh:FacetIds','Invalid facet IDs.');
            fields=fieldnames(facets);
            for k=1:numel(fields)
                name=fields{k};value=facets.(name);
                if strcmp(name,'Normals'),facets.(name)=value(:,ids);
                else,facets.(name)=value(ids,:);end
            end
        end

        function ratio = computeFaceScalingFactors(obj, elementIds, localFace)
            % COMPUTEFACESCALINGFACTORS Surface/volume mapping ratio.
            if nargin < 2
                elementIds = (1:obj.NElements).';
            end
            if nargin < 3
                localFace = 1;
            end
            ratio = obj.computeFaceJacobianDeterminants(elementIds, localFace) ./ ...
                obj.computeElementJacobianDeterminants(elementIds);
        end

    end
    methods (Access = protected)

        function ids = elementSelection(obj, ids)
            assert(isnumeric(ids) && isreal(ids) && (isvector(ids) || isempty(ids)) && ...
                   all(isfinite(ids)) && all(ids == fix(ids)) && all(ids >= 1 & ids <= obj.NElements), ...
                   'mdemat:data:mesh:Mesh:InvalidElements', 'Element IDs must be valid finite integers.');
            ids = double(ids(:));
        end

    end
end
