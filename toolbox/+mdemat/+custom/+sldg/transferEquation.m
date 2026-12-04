function equation=transferEquation(transfer,options)
%TRANSFEREQUATION Explicit stage mass and two-time transported history.
% transfer(tTo,tFrom) returns [lift,T], representing T*u_old+lift.
% This SL owner interprets the pair and certifies method/reaction coupling;
% residual-stage workspaces only consume its declared numerical actions.
arguments
    transfer (1,1) function_handle
    options.validateCoupling = []
end
if nargin(transfer)~=2,error('mdemat:sldg:TransferSignature','Transfer requires explicit destination and source epochs.');end
validator=@validateMethod;
if ~isempty(options.validateCoupling)
    if ~isa(options.validateCoupling,'function_handle')||~isscalar(options.validateCoupling)
        error('mdemat:sldg:TransferValidation','Provide one explicit coupling validator.');
    end
    validator=options.validateCoupling;
end
equation=struct('Type',"mdemat.transferredEquation",'Mass',@massAt, ...
    'History',@historyAt,'Validate',validator);
    function M=massAt(t)
        [~,M]=transfer(t,t);
    end
    function value=historyAt(to,from)
        [lift,T]=transfer(to,from);value={lift,T};
    end
end

function validateMethod(method,terms)
% Existing derived recurrences certify FE/BE/canonical ARS111 feedback.
name=string(class(method));prefix="mdemat.common.dae.structured.";
firstOrder=ismember(name,prefix+["FeIntegrator","BeIntegrator"]);
if name==prefix+"ExrkIntegrator"&&method.NStages==1
    firstOrder=isequal(method.A,0)&&isequal(method.b,1)&&isequal(method.c,0);
elseif name==prefix+"DirkIntegrator"&&method.NStages==1
    firstOrder=isequal(method.A,1)&&isequal(method.b,1)&&isequal(method.c,1);
elseif ismember(name,prefix+["ImexrkIntegrator","Ars111Integrator"])&&method.NStages==2
    firstOrder=isequal(method.AI,1)&&isequal(method.bI,1)&& ...
        isequal(method.AE,[0,0;1,0])&&isequal(method.bE,[1,0])&&isequal(method.c,[0,1]);
end
if firstOrder,return;end
for k=1:numel(terms)
    term=terms{k};if isempty(term),continue;end
    if ~isnumeric(term)||any(term~=0,'all')
        error('mdemat:ode:UnsupportedTransferCoupling', ...
            'This higher-order transfer/reaction recurrence is uncertified; use FE/BE/ARS111 or a derived transported flow.');
    end
end
end
