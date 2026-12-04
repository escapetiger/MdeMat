classdef CharacteristicElement < handle
    %CHARACTERISTICELEMENT Clipping workspace around a concrete reference element.
    % Space owns ReferenceElement; each semi-Lagrangian assembly owns its
    % own characteristic workspace and upstream integration pieces.
    properties (SetAccess=private)
        ReferenceElement
    end
    properties
        VolumePieces
        FluxPieces
    end
    properties (Dependent)
        Geometry
        Basis
        Volume
        Flux
        NDims
        NDofs
        NFluxes
        NVolumePieces
        NFluxPieces
    end
    methods
        function obj=CharacteristicElement(referenceElement)
            arguments
                referenceElement (1,1) mdemat.common.fem.Element
            end
            assert(isempty(referenceElement.Recipe)&& ...
                isa(referenceElement.Geometry,'mdemat.data.geometry.Orthotope')&& ...
                isa(referenceElement.Volume,'mdemat.common.integrate.Integrator')&& ...
                referenceElement.NFluxes==2*referenceElement.NDims, ...
                'mdemat:sldg:ReferenceElement','Characteristic clipping requires a concrete tensor expansion with volume and face rules.');
            assert(isequal(referenceElement.Geometry.BBox(:),repmat([-0.5;0.5],referenceElement.NDims,1)), ...
                'mdemat:sldg:ReferenceDomain','Characteristic clipping uses the centered unit reference box.');
            obj.ReferenceElement=referenceElement;
            obj.VolumePieces=struct();obj.FluxPieces=arrayfun(@(i)struct(),1:obj.NFluxes);
        end
        function v=get.Geometry(obj),v=obj.ReferenceElement.Geometry;end
        function v=get.Basis(obj),v=obj.ReferenceElement.Basis;end
        function v=get.Volume(obj),v=obj.ReferenceElement.Volume;end
        function v=get.Flux(obj),v=obj.ReferenceElement.Flux;end
        function v=get.NDims(obj),v=obj.ReferenceElement.NDims;end
        function v=get.NDofs(obj),v=obj.ReferenceElement.NDofs;end
        function v=get.NFluxes(obj),v=obj.ReferenceElement.NFluxes;end
        function v=eval(obj,varargin),v=obj.ReferenceElement.eval(varargin{:});end
        function v=diff(obj,varargin),v=obj.ReferenceElement.diff(varargin{:});end
        function n = get.NVolumePieces(obj)
            % GET.NVOLUMEPIECES Get the number of volume pieces.

            if isfield(obj.VolumePieces, 'n')
                n = obj.VolumePieces.n;
            else
                n = 0;
            end
        end

        function n = get.NFluxPieces(obj)
            % GET.NFLUXPIECES Get the number of flux pieces for each flux.

            n = zeros(1, obj.NFluxes);
            for i = 1:obj.NFluxes
                if isfield(obj.FluxPieces(i), 'n')
                    n(i) = obj.FluxPieces(i).n;
                end
            end
        end

        function obj = clipVolume(obj, v, ht, hx)
            %CLIPVOLUME Populate the public convenience view of clipped pieces.
            % Assemblies use clippedVolume and own their result independently.
            obj.VolumePieces = obj.clippedVolume(v,ht,hx);
        end

        function pieces = clippedVolume(obj, v, ht, hx)
            %CLIPPEDVOLUME Return independent characteristic subcell values.
            %   The result contains reference subcells, native quadratures,
            %   aligned upstream values and integer mesh-index shifts. It
            %   does not mutate the reference element's convenience view.

            arguments
                obj mdemat.custom.sldg.CharacteristicElement
                v(:, 1) double {mustBeReal, mustBeFinite, mustBeNonempty}
                ht(1, 1) double {mustBeReal, mustBeFinite}
                hx(:, 1) double {mustBeReal, mustBeFinite, mustBePositive}
            end

            nd = obj.NDims;
            assert(numel(v)==nd && numel(hx)==nd, 'mdemat:fem:CharacteristicShape', ...
                'Velocity and physical cell widths require one entry per axis.');

            %< Compute clipping geometry
            bbox = obj.Geometry.BBox;
            ratio = v(:) .* ht ./ hx(:);
            poi = ratio - floor(ratio) - 1 / 2;

            %< Initialize volume pieces structure
            pieces = struct();
            pieces.xc = zeros(nd, 2^nd);
            pieces.hx = zeros(nd, 2^nd);
            np = 0;

            %< Generate intersection pieces
            indexer = mdemat.data.index.MultiIndexer(shape = repmat(2, 1, nd));
            m = indexer.generate();
            for i = 1:2^nd
                x1 = poi;
                x2 = bbox((m(i, :) + (0:nd - 1) * 2)');
                xc = (x1 + x2) / 2;
                hx = abs(x2-x1);

                %< Skip degenerate pieces
                if any(hx == 0)
                    continue;
                end

                np = np + 1;
                pieces.xc(:, np) = xc;
                pieces.hx(:, np) = hx;
            end

            %< Handle case with no valid pieces
            if np == 0
                pieces.xc = zeros(nd, 1);
                pieces.hx = ones(nd, 1);
                np = 1;
            else
                pieces.xc = pieces.xc(:, 1:np);
                pieces.hx = pieces.hx(:, 1:np);
            end

            %< Compute piece boundaries
            pieces.xmin = pieces.xc - pieces.hx / 2;
            pieces.xmax = pieces.xc + pieces.hx / 2;
            pieces.n = np;

            %< Create function data objects for each piece
            pieces.eulerian = arrayfun(@(i) obj.Volume.copy(), 1:np);
            pieces.upstream = arrayfun(@(i) obj.Volume.copy(), 1:np);

            %< Set up integration points for each piece
            nq = obj.Basis.NFactorCodims;
            for i = 1:np
                a = pieces.xmin(:, i);
                b = pieces.xmax(:, i);
                bbox = [a(:).'; b(:).'];
                G = mdemat.data.geometry.Orthotope(bbox(:));
                pieces.eulerian(i).setPoints(G, nq);
                bbox = [-b(:).'; -a(:).'];
                G = mdemat.data.geometry.Orthotope(bbox(:));
                pieces.upstream(i).setPoints(G, nq);
            end

            %< Compute basis function values at integration points
            identity=eye(obj.NDofs);
            for i = 1:np
                Ie = pieces.eulerian(i);
                Iu = pieces.upstream(i);
                Xe = Ie.Nodes(1:nd, :);
                Xu = Iu.Nodes(1:nd, :);

                %< Set function values and derivatives
                Ie.Values=obj.ReferenceElement.eval(Xe,identity);
                Iu.Values=obj.ReferenceElement.eval(Xu,identity);
                partials=cell(1,nd);
                for axis=1:nd
                    order=zeros(1,nd);order(axis)=1;
                    partials{axis}=obj.ReferenceElement.diff(Xe,identity,order);
                end
                Ie.Partials={cat(3,partials{:})};
            end

            %< Compute index shifts for upstream element mapping
            pieces.indexShifts = zeros(nd, np);
            mm = ceil(ratio) .* (ratio > 0) + (floor(ratio) + 1) .* (ratio < 0);
            mm0 = -mm;
            mm1 = -mm + 1;
            for i = 1:np
                bb = pieces.xc(:, i) <= 0;
                pieces.indexShifts(:, i) = mm0 .* bb + mm1 .* (1 - bb);
            end
        end

        function obj = clipFlux(obj, v, ht, hx)
            % CLIPFLUX Set up flux piece data for semi-Lagrangian
            % transport.
            %
            %   obj = clipFlux(obj, v, ht, hx) computes the geometric
            %   intersections between element boundaries and upstream
            %   footprints, creating flux pieces with associated function
            %   data for accurate semi-Lagrangian discontinuous Galerkin
            %   integration. Each boundary face is processed to handle
            %   inflow and outflow contributions.
            %
            %   The method performs several operations for each boundary:
            %   1. Computes geometric intersection pieces on boundary faces
            %   2. Creates function data objects for inflow/outflow directions
            %   3. Sets up quadrature points and weights on boundary pieces
            %   4. Evaluates basis functions at boundary integration points
            %   5. Computes index shifts for upstream element mapping

            arguments
                obj mdemat.custom.sldg.CharacteristicElement
                v(:, 1) double {mustBeReal, mustBeFinite, mustBeNonempty}
                ht(1, 1) double {mustBeReal, mustBeFinite}
                hx(:, 1) double {mustBeReal, mustBeFinite, mustBePositive}
            end

            referenceBounds = reshape(obj.Geometry.BBox, 2, []);
            assert(numel(v)==obj.NDims && numel(hx)==obj.NDims, ...
                'mdemat:fem:CharacteristicShape', 'Velocity and cell widths require one entry per axis.');
            ratio = v(:) .* ht ./ hx(:);
            poi = ratio - floor(ratio) - 1 / 2;
            nd = obj.NDims;
            nf = 2 * nd; %< Number of boundary faces
            np = zeros(1, nf);

            %< Initialize flux pieces structure array
            obj.FluxPieces = arrayfun(@(i) struct(), 1:nf);
            for i = 1:nf
                obj.FluxPieces(i).xc = zeros(nd, 2^(nd - 1));
                obj.FluxPieces(i).hx = zeros(nd, 2^(nd - 1));
            end

            %< Generate intersection pieces for each boundary face
            for i = 1:nf
                d = floor((i - 1)/2) + 1; %< Spatial dimension index
                s = mod(i-1, 2) + 1; %< Side index (1=min, 2=max)

                for j = 1:2^(nd - 1)
                    %< Create multi-indexer for face geometry
                    shape = ones(1, nd) * 2;
                    shape(d) = 1; %< Collapsed dimension for face
                    indexer = mdemat.data.index.MultiIndexer(shape = shape);
                    m = indexer.linearToMulti(j);

                    %< Compute piece geometry
                    x1 = poi;
                    x2 = referenceBounds((m + (0:nd - 1) * 2)');
                    xc = (x1 + x2) / 2;
                    hx = abs(x2-x1);

                    %< Skip degenerate pieces (check reduced dimensions)
                    if any(hx([1:d - 1, d + 1:end]) == 0)
                        continue;
                    end

                    %< Set face-specific geometry
                    hx(d) = 0; %< Zero thickness in normal direction
                    xc(d) = referenceBounds(s, d); %< Position on boundary face

                    np(i) = np(i) + 1;
                    obj.FluxPieces(i).xc(:, np(i)) = xc;
                    obj.FluxPieces(i).hx(:, np(i)) = hx;
                end

                %< Handle case with no valid pieces
                if np(i) == 0
                    obj.FluxPieces(i).xc = zeros(nd, 1);
                    obj.FluxPieces(i).xc(d) = referenceBounds(s, d);
                    obj.FluxPieces(i).hx = ones(nd, 1);
                    obj.FluxPieces(i).hx(d) = 0;
                    np(i) = 1;
                else
                    obj.FluxPieces(i).xc = obj.FluxPieces(i).xc(:, 1:np(i));
                    obj.FluxPieces(i).hx = obj.FluxPieces(i).hx(:, 1:np(i));
                end

                %< Compute piece boundaries
                obj.FluxPieces(i).xmin = obj.FluxPieces(i).xc - obj.FluxPieces(i).hx / 2;
                obj.FluxPieces(i).xmax = obj.FluxPieces(i).xc + obj.FluxPieces(i).hx / 2;

                %< Store number of flux pieces
                obj.FluxPieces(i).n = np(i);
            end

            %< Create function data objects for each boundary and piece
            for i = 1:nf
                obj.FluxPieces(i).eulerian = arrayfun( ...
                    @(j, k) obj.Flux(i).copy(), ...
                    repmat((1:2).', 1, np(i)), repmat(1:np(i), 2, 1));
                obj.FluxPieces(i).upstream = arrayfun( ...
                    @(j, k) obj.Flux(i).copy(), ...
                    repmat((1:2).', 1, np(i)), repmat(1:np(i), 2, 1));
            end

            %< Set up integration points for each boundary and piece
            nq = obj.Basis.NFactorCodims;
            for i = 1:nf
                for j = 1:np(i)
                    a = obj.FluxPieces(i).xmin(:, j);
                    b = obj.FluxPieces(i).xmax(:, j);
                    bbox = [a(:).'; b(:).'];
                    G = mdemat.data.geometry.Orthotope(bbox(:));
                    obj.FluxPieces(i).eulerian(1, j).setBoundaryPoints(G, nq);
                    obj.FluxPieces(i).eulerian(2, j).setBoundaryPoints(G, nq);
                    bbox = [-b(:).'; -a(:).'];
                    G = mdemat.data.geometry.Orthotope(bbox(:));
                    obj.FluxPieces(i).upstream(1, j).setBoundaryPoints(G, nq);
                    obj.FluxPieces(i).upstream(2, j).setBoundaryPoints(G, nq);
                end
            end

            %< Compute basis function values at integration points
            identity=eye(obj.NDofs);
            for i = 1:nf
                d = floor((i - 1)/2) + 1; %< Spatial dimension index
                s = mod(i-1, 2) + 1; %< Side index

                for j = 1:np(i)
                    %< Eulerian inflow data
                    Iei = obj.FluxPieces(i).eulerian(1, j);
                    Xe = Iei.Nodes(1:nd, :);
                    Xe(d, :) = referenceBounds(s, d);
                    Iei.Values=obj.ReferenceElement.eval(Xe,identity);

                    %< Eulerian outflow data
                    Ieo = obj.FluxPieces(i).eulerian(2, j);
                    Xe = Ieo.Nodes(1:nd, :);
                    Xe(d, :) = referenceBounds(3-s, d); %< Opposite side
                    Ieo.Values=obj.ReferenceElement.eval(Xe,identity);

                    %< Upstream inflow data
                    Iui = obj.FluxPieces(i).upstream(1, j);
                    Xu = Iui.Nodes(1:nd, :);
                    Xu(d, :) = -poi(d);
                    Iui.Values=obj.ReferenceElement.eval(Xu,identity);

                    %< Upstream outflow data
                    Iuo = obj.FluxPieces(i).upstream(2, j);
                    Xu = Iuo.Nodes(1:nd, :);
                    if -poi(d) == referenceBounds(1, d)
                        Xu(d, :) = referenceBounds(2, d);
                    elseif -poi(d) == referenceBounds(2, d)
                        Xu(d, :) = referenceBounds(1, d);
                    end
                    Iuo.Values=obj.ReferenceElement.eval(Xu,identity);
                end
            end

            %< Compute index shifts for upstream element mapping
            for i = 1:nf
                obj.FluxPieces(i).indexShifts = zeros(nd, np(i));
                mm = ceil(ratio) .* (ratio > 0) + (floor(ratio) + 1) .* (ratio < 0);
                mm0 = -mm;
                mm1 = -mm + 1;
                for j = 1:np(i)
                    bb = obj.FluxPieces(i).xc(:, j) <= 0;
                    obj.FluxPieces(i).indexShifts(:, j) = mm0 .* bb + mm1 .* (1 - bb);
                end
            end
        end
    end

end
