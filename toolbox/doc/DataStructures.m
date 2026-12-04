function result = DataStructures()
%DATASTRUCTURES Small mathematical values and explicit numerical ownership.
%   After loading MdeMat, add its doc folder to call this example. It creates
%   no figures, files, global settings or optional-backend dependencies.
%
%   Quadrature represents Q[g]=sum W(q)*g(X(:,q)). Weights may be signed;
%   the numerical owner declares the coordinate chart and target measure.
%   A sampled field preserves ordered point and component identity. The two
%   values at x=0 below can be different DG traces, not a single-valued f(0).
%
%   Coefficient layouts store Names/Shapes, never an independently mutable
%   offset cache. Explicit selection excludes derived fields and multipliers
%   unless the numerical owner includes them. Parameter count need not equal
%   the dimension of a physical sum space with overlapping components.
%
%   Grid.uniform retains an affine descriptor; a general Grid stores explicit
%   axes and is not silently declared uniform. Geometry/Function/index/graph
%   structure is read-only; mesh caches and State workspaces own mutable state.
%   Time is an ordinary value: prepare, perform a successful step, then commit.
%
%   See also mdemat.data.sample.quadratureData, mdemat.data.sample.fieldSamples,
%   mdemat.data.index.blockLayout, mdemat.common.execution.timeData, StateFiles.
quadrature = mdemat.data.sample.quadratureData([0, 1, 2], [-1, 3, -1]);
traces = mdemat.data.sample.fieldSamples([1, 2], 1, ...
    coordinates=[0, 0], elementIds=[1, 2], traceIds=[2, 1]);
mesh = mdemat.data.mesh.Grid.uniform([0, 1], 3);
space = mdemat.common.fem.Space(mesh, ...
    mdemat.common.fem.orthotopeExpansion(1, 0));
state = mdemat.custom.execution.SpatialState(space);
state.Dofs = struct('u', (1:3).', 'derived', ones(3, 2));
layout = state.coefficientLayout("u");
decoded = state.historyDofs([1; 2; 3], layout);
time = mdemat.common.execution.timeData(0.2);
prepared = mdemat.common.execution.prepareTime(time, 0.1);
time = mdemat.common.execution.commitTime(prepared);
result = struct('Quadrature', quadrature, 'TraceSamples', traces, ...
    'Layout', layout, 'Decoded', decoded, 'Coordinates', mesh.collocate(0.5), 'Time', time);
end
