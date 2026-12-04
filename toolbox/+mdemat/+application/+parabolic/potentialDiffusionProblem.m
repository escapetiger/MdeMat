function problem=potentialDiffusionProblem(potential,derivative,initial,options)
%POTENTIALDIFFUSIONPROBLEM Periodic scalar u_t=(A(u))_xx-div F+S.
%   Potential(u) and Derivative(u) preserve a row of real samples. The
%   nonnegative diffusivityBound bounds A' on every state encountered.
%   Source is a real scalar or Source(X,t,u). Initial is a physical scalar
%   or Initial(X); supplied coefficient vectors use solve initialCoefficients.
%   Optional convection is a scalar periodic conservationLawProblem with no
%   source. Its physical flux is combined once with the DoC diffusion/source.
%   A(u) depends only on u: A(x)*u would describe a different PDE from
%   div(A(x)*grad(u)). Use the general diffusion solver for that problem.
arguments
    potential (1,1) function_handle
    derivative (1,1) function_handle
    initial
    options.diffusivityBound (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.secant = []
    options.source = 0
    options.convection (1,1) struct = struct()
end
if ~(isa(initial,'function_handle')&&isscalar(initial))&&~realScalar(initial)
    error('mdemat:potentialDiffusion:Initial','Initial is a finite real scalar or a physical-field function.');
end
if ~(isa(options.source,'function_handle')&&isscalar(options.source))&&~realScalar(options.source)
    error('mdemat:potentialDiffusion:Source','Source is a finite real scalar or Source(X,t,u).');
end
if ~isempty(options.secant)&&~(isa(options.secant,'function_handle')&&isscalar(options.secant))
    error('mdemat:potentialDiffusion:Secant','Secant must be empty or a divided-difference callback.');
end
convection=options.convection;
if ~isempty(fieldnames(convection))
    required={'Components','Flux','WaveSpeed','BoundaryType','BoundaryState','Source'};
    if ~all(isfield(convection,required))||~isequal(convection.Components,1)|| ...
            ~isequal(string(convection.BoundaryType),"periodic")|| ...
            ~(isempty(convection.Source)||realScalar(convection.Source)&&convection.Source==0)
        error('mdemat:potentialDiffusion:Convection','Use a scalar periodic conservation problem with an empty or zero source.');
    end
    convection.Source=[];
end
problem=struct('Type',"mdemat.potentialDiffusionProblem",'Potential',potential,'Derivative',derivative, ...
    'DiffusivityBound',options.diffusivityBound,'Secant',options.secant,'Initial',initial, ...
    'Source',options.source,'Convection',convection,'BoundaryType',"periodic");
end
function yes=realScalar(value)
yes=isnumeric(value)&&isreal(value)&&isscalar(value)&&isfinite(value);
end
