function [axes,shape,count] = fdmValidatePlan(plan)
if ~isstruct(plan)||~isscalar(plan)||~all(isfield(plan, ...
        {'Version','Grid','Location','Periodic','Orders','AxisStencils','AxisExtensions','Settings'}))||plan.Version~=1
    error('mdemat:fdm:InvalidPlan','Invalid derivative plan record.');
end
if ~isa(plan.Grid,'mdemat.data.mesh.Grid')
    error('mdemat:fdm:InvalidPlan','Plan Grid must be a data.mesh.Grid.');
end
orders=plan.Orders;d=plan.Grid.NDims;
if ~isstruct(plan.Settings)||~isscalar(plan.Settings)|| ...
        ~all(isfield(plan.Settings,{'Widths','BoundaryWidths','MaxBytes'}))|| ...
        numel(plan.Settings.Widths)~=d||numel(plan.Settings.BoundaryWidths)~=d
    error('mdemat:fdm:InvalidPlan','Invalid derivative plan settings.');
end
[axes,shape,count]=fdmLayout(plan.Grid,plan.Location,plan.Periodic,plan.Settings.MaxBytes);
if ~isnumeric(orders)||~isreal(orders)||size(orders,2)~=d||isempty(orders)|| ...
        any(~isfinite(orders)|orders~=fix(orders)|orders<0,'all')|| ...
        ~iscell(plan.AxisStencils)||numel(plan.AxisStencils)~=d|| ...
        ~iscell(plan.AxisExtensions)||numel(plan.AxisExtensions)~=d
    error('mdemat:fdm:InvalidPlan','Invalid derivative orders or axis factor layout.');
end
for j=1:d
    if ~iscell(plan.AxisStencils{j})||numel(plan.AxisStencils{j})<max(orders(:,j))
        error('mdemat:fdm:InvalidPlan','Missing axis differentiation factors.');
    end
    extension=plan.AxisExtensions{j};
    if ~isempty(extension)
        if ~all(isfield(extension,{'Eext','Bext','SourceNodes','BoundaryOrdering'})) || ...
                size(extension.Eext,2)~=shape(j)||size(extension.Eext,1)~=numel(extension.SourceNodes)|| ...
                size(extension.Bext,1)~=numel(extension.SourceNodes)||~allfinite(extension.Eext)|| ...
                ~allfinite(extension.Bext)||any(diff(extension.SourceNodes)<=0)
            error('mdemat:fdm:InvalidPlan','Invalid axis ghost extension.');
        end
        [present,realRows]=ismember(axes{j},extension.SourceNodes);
        if ~all(present)||~isequal(extension.Eext(realRows,:),speye(shape(j)))||nnz(extension.Bext(realRows,:))~=0
            error('mdemat:fdm:InvalidPlan','Ghost extension must preserve every real sample exactly.');
        end
    end
    for m=unique(orders(:,j)).'
        if m==0,continue;end
        factor=plan.AxisStencils{j}{m};source=shape(j);
        if ~isempty(extension),source=numel(extension.SourceNodes);end
        if ~isstruct(factor)||~all(isfield(factor,{'TargetSize','SourceSize','DerivativeOrder'}))|| ...
                factor.TargetSize~=shape(j)||factor.SourceSize~=source||factor.DerivativeOrder~=m
            error('mdemat:fdm:InvalidPlan','Axis factor dimensions/order do not match the Grid and requested term.');
        end
    end
end
end
