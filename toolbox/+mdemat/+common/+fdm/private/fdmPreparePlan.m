function plan=fdmPreparePlan(grid,orders,options,stencilBuilder)
%FDMPREPAREPLAN Shared tensor preparation; the owner supplies its real stencil stage.
[axes,shape,~,location,periodic]=fdmLayout(grid,options.location,options.periodic,options.maxBytes);d=numel(shape);
if isempty(orders)||size(orders,2)~=d,error('mdemat:fdm:DerivativeOrder','orders must have one column per Grid axis.');end
width=expand(options.widths,d);boundaryWidth=options.boundaryWidths;
if isempty(boundaryWidth),boundaryWidth=width;end
bw=expand(boundaryWidth,d);
closures=options.axisClosures;if isempty(closures),closures=cell(1,d);end
if numel(closures)~=d,error('mdemat:fdm:InvalidClosure','axisClosures must have one entry per axis.');end
fdmBudget(8*sum(shape.*max(width,bw))*4,options.maxBytes);
factors=cell(1,d);extensions=cell(1,d);vertices=grid.Vertices;
for axis=1:d
    extensions{axis}=fdmMergeClosures(axes{axis},closures{axis},options.maxBytes);
    if ~isempty(extensions{axis}) && (periodic(axis)||any(sum(orders>0,2)>1 & orders(:,axis)>0))
        error('mdemat:fdm:GhostMixedDerivative','Ghost closure is supported only for unmixed terms on nonperiodic axes.');
    end
    factors{axis}=cell(1,max(orders(:,axis)));
    requested=unique(orders(:,axis));requested(requested==0)=[];
    for m=requested(:).'
        if m>=shape(axis) && isempty(extensions{axis})
            error('mdemat:fdm:DerivativeOrder','Insufficient distinct axis samples.');
        end
        closure="onesided";ghost=zeros(0,1);period=0;
        if periodic(axis)
            closure="periodic";v=vertices{axis};period=v(end)-v(1);
            if ~isfinite(period),error('mdemat:fdm:InvalidPeriod','Period is outside representable range.');end
        elseif ~isempty(extensions{axis})
            closure="ghost";source=extensions{axis}.SourceNodes;ghost=source(~ismember(source,axes{axis}));
        end
        settings=struct('width',width(axis),'boundaryWidth',bw(axis),'closure',closure, ...
            'period',period,'ghostNodes',ghost,'uniform',grid.IsUniform,'maxBytes',options.maxBytes);
        factors{axis}{m}=stencilBuilder(axes{axis},m,settings);
    end
end
plan=struct('Version',1,'Grid',grid,'Location',location,'Periodic',periodic, ...
    'Orders',orders,'AxisStencils',{factors},'AxisExtensions',{extensions}, ...
    'Settings',struct('Widths',width,'BoundaryWidths',bw,'MaxBytes',options.maxBytes));
end
function value=expand(value,d)
if isscalar(value),value=repmat(value,1,d);end
if numel(value)~=d,error('mdemat:fdm:Layout','Widths must be scalar or one per axis.');end
end
