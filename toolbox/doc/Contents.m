% MdeMat 1.0.0 callable guides — actual mathematical methods and resources.
%
% Problem workbench and application use
%   ExperimentWindow       - Native GUI problem selection, parameters, plots and reports.
%   ApplicationSolvers     - Complete application solvers and explicit output.
%   GettingStarted         - Independent finite-difference quadratic solution.
%   ObjectSolvers          - Reusable Poisson/heat owners and interpolation.
%
% Concrete methods and real stage inheritance
%   MethodExtensions       - Inherit RK4 and modify its second mathematical stage.
%   ProjectMethodExtensions - Extend concrete forms, operators and observation.
%   RepresentationMethods  - Richardson/filter methods and owned projection.
%   NumericalProcesses     - Ordinary ODE, product mass and residual DAE.
%   FunctionsAndQuadrature - Numerical functions and declared measures.
%   NativeAcceleration     - Optional C stencil action and MATLAB reference.
%
% Data, configuration, persistence and observation
%   DataStructures         - Field identity, coefficient layouts and Time.
%   Configuration          - Value configuration and explicit validation.
%   StateFiles             - Numeric State persistence and callback ownership.
%   Assessment             - Physical errors and convergence inputs.
%   RuntimeReports         - Accepted progress and scoped runtime reports.
%   TableFiles             - Exact table metadata and explicit file output.
%   Graphics               - Independent figures and sampled reconstructed fields.
%
% Add doc explicitly to call its teaching functions. Helper subclasses in
% +methodexamples and +projectmethods belong to these guides, not the GUI.
%
% Application examples are organized by mathematical problem only:
%   examples/ode            - Stiff scalar ODE, convergence and Van der Pol.
%   examples/elliptic       - Elliptic/Poisson problems and ellipticStudy.
%   examples/hyperbolic     - Burgers, coupled/reflecting transport and accuracy studies.
%   examples/parabolic     - Diffusion/heat and diffusionStudy.
%   examples/plasma        - Kinetic plasma studies and explicit postprocessing.
%   examples/radiation     - Space/angular radiation transport studies.
%
% Only add the selected problem directory for command-line examples.
% mdemat.experiments needs no manual example path. Selection and sample loading
% do not start numerical work. The experiment page edits common controls and
% specific values; advanced JSON is reserved for declared structure records.
%
% Numerical entries return Version/Problem/Experiment/MeshType/State/Solution/
% Tables/Report/Manifest/Visualization/Details. Complete and partial accepted
% results remain distinct. Stop requests are honored at committed numerical
% boundaries, not inside atomic native kernels. Reports expose accepted time,
% completed cases and sampled MATLAB memory; sampled maxima are not true peaks.
%
% Pure method/geometry/FEM verification fixtures and third-party Ganapol are
% not installed application entries. See README.md for mathematical scope.
