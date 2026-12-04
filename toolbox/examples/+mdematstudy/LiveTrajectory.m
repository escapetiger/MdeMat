classdef LiveTrajectory < handle
    %LIVETRAJECTORY Display accepted ODE trajectories with bounded redraw cost.
    % Full histories belong to the example. Rendering samples at most 2000
    % existing history points and never modifies an integrator or its clock.
    properties (SetAccess=private)
        Figures = gobjects(0)
    end
    properties (Access=private)
        Enabled
        Title
        Axes = gobjects(0)
        Lines = cell(0,1)
        Methods = strings(0,1)
        Groups = strings(0,1)
        Representatives = cell(0,1)
        Style
        Clock
        LastFrame = -Inf
        LastMethod = ""
        Reference = []
        ReferenceLines = gobjects(0,1)
        PlotTimes = []
        NextNodes = zeros(0,1)
        LastObservedTimes = zeros(0,1)
    end
    methods
        function obj=LiveTrajectory(enabled,title,options)
            arguments
                enabled (1,1) logical
                title (1,1) string
                options.reference = []
                options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative} = []
            end
            assert(isempty(options.reference)||isa(options.reference,'function_handle')&&isscalar(options.reference), ...
                'mdemat:example:LiveReference','A live reference must be the current example''s explicit callback.');
            obj.Enabled=logical(enabled);obj.Title=string(title);obj.Clock=tic;obj.Reference=options.reference;
            assert(all(diff(options.plotTimes)>0),'mdemat:example:PlotTimes','plotTimes must be strictly increasing.');
            obj.PlotTimes=options.plotTimes;
            if obj.Enabled
                obj.Style=mdemat.utils.visual.plotStyle();
            end
        end
        function update(obj,method,times,values,lastIndex,force)
            if nargin<6,force=false;end
            if ~obj.Enabled,return;end
            stamp=toc(obj.Clock);method=string(method);
            index=find(obj.Methods==method,1);
            if isempty(index)
                obj.Methods(end+1,1)=method;index=numel(obj.Methods);
                obj.NextNodes(index)=1;obj.LastObservedTimes(index)=-Inf;
            end
            time=times(lastIndex);requested=[];
            if time<obj.LastObservedTimes(index),obj.NextNodes(index)=1;end
            obj.LastObservedTimes(index)=time;
            if ~isempty(obj.PlotTimes)
                remaining=obj.PlotTimes(obj.NextNodes(index):end);
                tolerance=32*eps(max(abs(time),abs(remaining)));
                reached=remaining<=time|(time>0&remaining>0&remaining-time<=tolerance);
                requested=remaining(reached);if isempty(requested),return;end
                obj.NextNodes(index)=obj.NextNodes(index)+numel(requested);
            elseif ~force&&method==obj.LastMethod&&stamp-obj.LastFrame<.125
                return;
            end
            family=method;
            if contains(method," / dt="),family=extractBefore(method," / dt=");end
            group=find(obj.Groups==family,1);
            if isempty(group),obj.Groups(end+1,1)=family;group=numel(obj.Groups);end
            attributes=mdemat.utils.visual.curveStyle(obj.Style,key=lower(family));
            native=namedargs2cell(attributes);
            count=size(values,1);
            if isempty(obj.Figures)
                obj.Figures=gobjects(count,1);obj.Axes=gobjects(count,1);
                for component=1:count
                    obj.Figures(component)=mdemat.utils.visual.createFigure( ...
                        name=obj.Title+" · u_"+component+" · 接受态轨迹");
                    obj.Axes(component)=axes('Parent',obj.Figures(component));
                    hold(obj.Axes(component),'on');grid(obj.Axes(component),'on');
                    xlabel(obj.Axes(component),'t');ylabel(obj.Axes(component),"u_"+component);
                    mdemat.utils.visual.applyAxesStyle(obj.Axes(component),obj.Style);
                end
                control=mdemat.common.execution.currentControl();
                if ~isempty(control),control.addVisualization("ode_live",obj.Figures);end
            end
            selected=unique(round(linspace(1,lastIndex,min(2000,lastIndex))));
            for component=1:count
                if ~isgraphics(obj.Figures(component)),continue;end
                if size(obj.Lines,1)<index||size(obj.Lines,2)<component|| ...
                        isempty(obj.Lines{index,component})||~isgraphics(obj.Lines{index,component})
                    representative=size(obj.Representatives,1)<group||size(obj.Representatives,2)<component|| ...
                        isempty(obj.Representatives{group,component})||~isgraphics(obj.Representatives{group,component});
                    visibility='off';if representative,visibility='on';end
                    obj.Lines{index,component}=plot(obj.Axes(component),times(selected), ...
                        values(component,selected),native{:},'DisplayName',char(family),'HandleVisibility',visibility);
                    if representative
                        obj.Representatives{group,component}=obj.Lines{index,component};
                        obj.updateLegend(component);
                    end
                else
                    set(obj.Lines{index,component},'XData',times(selected),'YData',values(component,selected));
                end
                if ~isempty(obj.Reference)
                    reference=obj.Reference(times(selected));
                    if isvector(reference)&&count==1,reference=reshape(reference,1,[]);end
                    assert(isnumeric(reference)&&isequal(size(reference),[count,numel(selected)])&&all(isfinite(reference),'all'), ...
                        'mdemat:example:LiveReference','The reference must match the actual displayed accepted times.');
                    if numel(obj.ReferenceLines)<component||~isgraphics(obj.ReferenceLines(component))
                        obj.ReferenceLines(component,1)=line(obj.Axes(component),times(selected),reference(component,:), ...
                            'Color',[0,0,0],'LineStyle','-','LineWidth',3,'Marker','none', ...
                            'Tag','MdeMatReference','DisplayName','Exact');obj.updateLegend(component);
                    else
                        obj.ReferenceLines(component).XData=times(selected);
                        obj.ReferenceLines(component).YData=reference(component,:);
                    end
                end
                label=sprintf('%s, accepted t = %.6g',method,time);
                if ~isempty(requested),label=label+"; requested "+string(jsonencode(requested));end
                title(obj.Axes(component),label,'Interpreter','none');
            end
            obj.LastMethod=method;
            if ~isempty(requested)||force,drawnow;else,drawnow limitrate;end
            obj.LastFrame=toc(obj.Clock);
        end
    end
    methods (Access=private)
        function updateLegend(obj,component)
            handles=gobjects(0,1);
            for g=1:size(obj.Representatives,1)
                if size(obj.Representatives,2)>=component&&~isempty(obj.Representatives{g,component})&& ...
                        isgraphics(obj.Representatives{g,component})
                    handles(end+1,1)=obj.Representatives{g,component}; %#ok<AGROW>
                end
            end
            if numel(obj.ReferenceLines)>=component&&isgraphics(obj.ReferenceLines(component))
                handles(end+1,1)=obj.ReferenceLines(component);
            end
            legend(obj.Axes(component),handles,'Interpreter','none','Location','best','AutoUpdate','off');
            mdemat.utils.visual.applyAxesStyle(obj.Axes(component),obj.Style);
        end
    end
end
