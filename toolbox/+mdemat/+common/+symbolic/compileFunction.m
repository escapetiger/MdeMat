function [compiled,report]=compileFunction(symbolic,maxDerivativeOrder,options)
%COMPILEFUNCTION Compile a trusted symbolic definition into an author record.
%   Handles are expression-by-derivative-order. The record is an independent
%   snapshot, never a cache installed in the data carrier or numeric checkpoint.
arguments
    symbolic (1,1) mdemat.data.function.SymbolicFunction
    maxDerivativeOrder (1,1) double {mustBeFinite,mustBeInteger,mustBeNonnegative}=0
    options.maxHandles (1,1) double {mustBeFinite,mustBeInteger,mustBePositive}=100000
end
if symbolic.NDims~=1 && maxDerivativeOrder>0
    error('mdemat:common:symbolic:SymbolicFunction:NotCompilable', ...
        'Derivative columns require exactly one input variable.');
end
count=symbolic.NCodims*(maxDerivativeOrder+1);
if count>options.maxHandles || maxDerivativeOrder+1>options.maxHandles
    error('mdemat:symbolic:CompileBudget','Compilation exceeds the explicit maxHandles budget.');
end
orders=0:maxDerivativeOrder;
handles=cell(symbolic.NCodims,numel(orders));
variables=symbolic.Variables;
argumentsCell=num2cell(variables);
points=repmat({[0.173,0.371]},1,symbolic.NDims);
for row=1:symbolic.NCodims
    for column=1:numel(orders)
        expression=symbolic.Expressions(row);
        if orders(column)>0, expression=diff(expression,variables(1),orders(column)); end
        handle=matlabFunction(expression,'Vars',argumentsCell);
        value=handle(points{:});
        if ~isnumeric(value) || ~(isscalar(value) || isequal(size(value),[1,2]))
            error('mdemat:symbolic:CompileShape','Expressions must vectorize scalar point evaluations.');
        end
        handles{row,column}=handle;
    end
end
identity=symbolic.DefinitionIdentity;
identity.DerivativeOrders=orders; identity.MaxHandles=options.maxHandles;
compiled=struct('Schema','mdemat.symbolic.compiled.v1','SourceIdentity',identity, ...
    'VariableNames',{identity.VariableNames},'ExpressionText',{identity.ExpressionText}, ...
    'DerivativeOrders',orders,'Handles',{handles});
report=struct('Status','compiled','HandleCount',count,'MaxHandles',options.maxHandles, ...
    'DerivativeOrders',orders);
end
