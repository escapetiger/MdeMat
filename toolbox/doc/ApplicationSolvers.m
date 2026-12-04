function result = ApplicationSolvers()
%APPLICATIONSOLVERS Run bounded radiation and plasma problems silently.
%   R=ApplicationSolvers() returns ordinary values, with no files or figures.
%   Equations and code components are indexed in docs/mathematics/plasma.md
%   and radiation.md in the source distribution.
%
%   Plasma: epsilon*f_t+v*f_x+E*f_v=collision, -phi_xx=rho-rhoi.
%   initial(X,nh) returns ordered Hermite coefficients, not samples of f/M.
%   The example below is a uniform Maxwellian at T=.7 on periodic [0,2*pi].
%   A prescribed nonuniform equilibrium must also satisfy
%   E_inf=-phi_inf' and rho_i=rho_inf+phi_inf''; constant ion density cannot
%   be inferred from a nonconstant Boltzmann equilibrium.
%
%   Radiation: f_t+v*f_x=sigma*(E*rho-f). Velocity sum weights are physical
%   representation scalings. Macro moments and micro coefficients are
%   different coordinates; public solve preserves that decomposition.
%   xBasisOrder=p+1; total local DOFs depend on the element family and pattern.
%
%   Public runtime=struct(...) explicitly enables value progress; an empty
%   default is silent. Numerical examples expose plot/outputDirectory/overwrite, meshType/
%   meshSeed and all declared physical/study controls as one set of named
%   options, returning a single standard result. Adjacent .options.json
%   defaults < personal configFile data < explicit named values, including
%   explicit equal-default values and []. Every run uses those numerical
%   controls directly; plotTimes selects requested display nodes without
%   changing numerical steps. Internal Config/Scheme APIs are unchanged.
%   Study cache reuse compares explicit model identity and accepted time;
%   filenames alone do not certify a scientific reference.
%
%   See also mdemat.application.plasma.problem, mdemat.application.plasma.solve,
%   mdemat.application.radiation.problem, mdemat.application.radiation.solve,
%   RuntimeReports, TableFiles.
mesh = mdemat.data.mesh.Grid.uniform([0,2*pi],3);
spatial = mdemat.common.fem.Space(mesh, ...
    mdemat.common.fem.orthotopeExpansion(1, 1, representation="nodal"));
temperature = 0.7;
hermite =  ...
    mdemat.common.spm.hermiteSpace(1,4,temperature=temperature);
initial = @(x,nh) [ones(1,size(x,2));zeros(nh-1,size(x,2))];
problem = mdemat.application.plasma.problem(spatial,hermite,initial, ...
    0.002,0.001,method='ap');
plasma = mdemat.application.plasma.solve(problem);
velocities = [-1,0,1];
plasmaValues = plasma.state.distribution(0,velocities);
macro =  ...
    mdemat.common.spm.angularSpace(1,1,reduction='symmetry');
micro =  ...
    mdemat.custom.kinetic.angularSamples(1,3,reduction='symmetry');
velocity = mdemat.custom.kinetic.WeightedSumSpace(macro,micro);
problem = mdemat.application.radiation.problem(spatial,velocity,1, ...
    0.002,0.001,config=struct('scattering',1,'decomposition','full'));
radiation = mdemat.application.radiation.solve(problem);
result = struct('PlasmaValues',plasmaValues, ...
    'MaxwellianReference',exp(-velocities.^2/(2*temperature))/sqrt(2*pi*temperature), ...
    'PlasmaMass',plasma.diagnostics.mass(end), ...
    'RadiationValues',radiation.state.distribution(0,micro.Projection.Nodes), ...
    'RadiationMass',radiation.diagnostics.mass(end), ...
    'AcceptedTimes',[plasma.times(end),radiation.times(end)]);
end
