function [values, reference, physical] = neighborTraceValues(space, elements, localFace, neighbors, neighborFaces)
    % NEIGHBORTRACEVALUES Evaluate trial traces at the test side's physical points.
    %   Each page aligns exactly with one selected element, preserving the test
    %   quadrature order. A neighboring simplex can parameterize the same face
    %   with a different vertex permutation. Periodic partners additionally use
    %   their geometric translation. No independent sorting of points occurs.
    arguments
        space (1, 1) mdemat.common.fem.Space
        elements {mustBeInteger, mustBePositive}
        localFace (1, 1) double {mustBeInteger, mustBePositive}
        neighbors {mustBeInteger, mustBePositive}
        neighborFaces {mustBeInteger, mustBePositive}
    end
    elements = elements(:);
    neighbors = neighbors(:);
    neighborFaces = neighborFaces(:);
    if isscalar(neighborFaces)
        neighborFaces = repmat(neighborFaces, numel(elements), 1);
    end
    assert(numel(elements) == numel(neighbors) && numel(elements) == numel(neighborFaces), ...
           'mdemat:common:fem:neighborTraceValues:SelectionMismatch', 'Trace selections must have matching counts.');
    nodes = space.Element.Flux(localFace).Nodes;
    d = space.NDims;
    nq = size(nodes, 2);
    ne = numel(elements);
    reference = zeros(d, nq, ne);
    physical = reference;
    mesh = space.Mesh;
    if isa(mesh, 'mdemat.data.mesh.Grid')
        ref = nodes;
        ref(ceil(localFace / 2), :) = -ref(ceil(localFace / 2), :);
        reference = repmat(ref, 1, 1, ne);
        physical = reshape(mesh.collocate(ref, neighbors), d, nq, ne);
    else
        inverse = mesh.computeElementInverseJacobians(neighbors);
        for k = 1:ne
            current = mesh.collocate(nodes, elements(k));
            testIds = mesh.Elements(elements(k), mesh.LocalFaces(localFace, :));
            trialIds = mesh.Elements(neighbors(k), mesh.LocalFaces(neighborFaces(k), :));
            if ~isequal(sort(testIds), sort(trialIds))
                testCenter = mean(mesh.Vertices(testIds, :), 1).';
                trialCenter = mean(mesh.Vertices(trialIds, :), 1).';
                current = current + trialCenter - testCenter;
            end
            origin = mesh.Vertices(mesh.Elements(neighbors(k), 1), :).';
            reference(:, :, k) = inverse(:, :, k) * (current - origin);
            physical(:, :, k) = current;
        end
    end
    values = space.Element.eval(reshape(reference, d, []),eye(space.NLocalDofs));
    values = reshape(values, space.NLocalDofs, nq, ne);
    physical = reshape(physical, d, []);
end
