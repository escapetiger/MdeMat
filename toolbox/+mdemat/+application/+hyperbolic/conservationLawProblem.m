function problem=conservationLawProblem(flux,waveSpeed,initial,options)
%CONSERVATIONLAWPROBLEM Real balance law u_t+div F(x,t,u)=S(x,t,u).
% Flux(X,t,U): m-by-d-by-nq, WaveSpeed(X,t,UL,UR,n): 1-by-nq.
% Initial(X): m-by-nq; a numeric m-by-1 value is a constant physical field.
% Source(X,t,U): m-by-nq, or a numeric m-by-1 constant. The wave-speed
% callback must bound normal characteristics; |F| is not that bound.
% Exterior boundaries supply a Riemann state BoundaryState(X,t,Uminus,n).
% Outflow copies Uminus. Periodic geometry must be paired and physical model
% data periodic. No boundary condition is inferred from a component's name.
arguments
    flux (1,1) function_handle
    waveSpeed (1,1) function_handle
    initial
    options.components (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeInteger} = 1
    options.source = []
    options.boundaryType (1,1) string {mustBeMember(options.boundaryType,["periodic","outflow","exterior"])} = "periodic"
    options.boundaryState = []
end
m=options.components;
if ~(isa(initial,'function_handle')&&isscalar(initial))&&~constantField(initial,m)
    error('mdemat:conservation:Initial','Initial must be a physical field callback or a finite real components-by-1 constant.');
end
if ~isempty(options.source)&&~(isa(options.source,'function_handle')&&isscalar(options.source))&&~constantField(options.source,m)
    error('mdemat:conservation:Source','Source must be empty, a callback or a finite real components-by-1 constant.');
end
if options.boundaryType=="exterior"
    if ~(isa(options.boundaryState,'function_handle')&&isscalar(options.boundaryState))
        error('mdemat:conservation:Boundary','Exterior boundaries require BoundaryState(X,t,Uminus,n).');
    end
elseif ~isempty(options.boundaryState)
    error('mdemat:conservation:Boundary','Periodic/outflow boundaries have no external-state callback.');
end
if isnumeric(initial),initial=double(initial);end
if isnumeric(options.source),options.source=double(options.source);end
problem=struct('Type',"mdemat.conservationLawProblem",'Flux',flux,'WaveSpeed',waveSpeed, ...
    'Initial',initial,'Components',m,'Source',options.source, ...
    'BoundaryType',options.boundaryType,'BoundaryState',options.boundaryState);
end
function yes=constantField(value,m)
yes=isnumeric(value)&&isreal(value)&&isequal(size(value),[m,1])&&all(isfinite(value),'all');
end
