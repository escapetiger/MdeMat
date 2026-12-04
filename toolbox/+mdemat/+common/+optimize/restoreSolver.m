function solver=restoreSolver(record,options)
%RESTORESOLVER Fixed builtin methods or an explicitly supplied exact prototype.
% Runtime bindings are provided by the trusted prototype, never saved code.
arguments
    record (1,1) struct
    options.prototype=[]
end
[~,live]=rootIdentityData(record);
if live,error('mdemat:optimize:InvalidPolicy','Saved records cannot contain executable callbacks or native factors.');end
fields={'Format';'Version';'Identity';'Options';'LinearMethod';'RequiresPrototype'};
if ~isequal(sort(fieldnames(record)),sort(fields))||~strcmp(record.Format,'mdemat.rootSolverPolicy')|| ...
        ~isequal(record.Version,1)||~islogical(record.RequiresPrototype)||~isscalar(record.RequiresPrototype)
    error('mdemat:optimize:InvalidPolicy','Invalid root method record grammar.');
end
if ~isstruct(record.Options)||~isscalar(record.Options)||~isstruct(record.Identity)||~isscalar(record.Identity)|| ...
        ~isfield(record.Identity,'Class')||~(ischar(record.Identity.Class)&&isrow(record.Identity.Class))
    error('mdemat:optimize:InvalidPolicy','Missing scalar options or concrete identity.');
end
if ~isempty(record.LinearMethod)&&(~isstruct(record.LinearMethod)||~isscalar(record.LinearMethod)|| ...
        ~isequal(sort(fieldnames(record.LinearMethod)),sort({'Identity';'Descriptor'})))
    error('mdemat:optimize:InvalidPolicy','Invalid nested linear method description.');
end
if ~isempty(options.prototype)
    prototype=options.prototype;
    if ~(isa(prototype,'mdemat.common.optimize.NewtonSolver')||isa(prototype,'mdemat.common.optimize.FixedPointSolver'))|| ...
            ~isequaln(mdemat.common.optimize.describeSolver(prototype),record)
        error('mdemat:optimize:PolicyIdentity','The trusted prototype must match exact method, parameters and runtime-binding roles.');
    end
    solver=prototype.cloneConfiguration();return;
end
if record.RequiresPrototype,error('mdemat:optimize:PolicyIdentity','This method requires its explicit trusted prototype/model rebinding.');end
policy=record.Options;
if ~isempty(record.LinearMethod)
    policy.linearSolver=mdemat.common.linalg.restoreSolver(record.LinearMethod.Descriptor);
end
if ~isstruct(record.Identity)||~isscalar(record.Identity)||~isfield(record.Identity,'Class')
    error('mdemat:optimize:InvalidPolicy','Missing concrete identity.');
end
switch string(record.Identity.Class)
    case 'mdemat.common.optimize.FixedPointSolver',solver=mdemat.common.optimize.FixedPointSolver(policy);
    case 'mdemat.common.optimize.NewtonSolver',solver=mdemat.common.optimize.NewtonSolver(policy);
    case 'mdemat.common.optimize.NewtonKrylovSolver',solver=mdemat.common.optimize.NewtonKrylovSolver(policy);
    case 'mdemat.common.optimize.PreconditionedNewtonKrylovSolver',solver=mdemat.common.optimize.PreconditionedNewtonKrylovSolver(policy);
    otherwise,error('mdemat:optimize:PolicyIdentity','Unknown saved classes are never constructed.');
end
if ~isequaln(mdemat.common.optimize.describeSolver(solver),record)
    error('mdemat:optimize:PolicyIdentity','Method or parameter identity differs after reconstruction.');
end
end
