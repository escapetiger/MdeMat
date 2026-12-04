classdef LiveField < handle
    %LIVEFIELD Render accepted physical samples and an explicit model reference.
    % References are evaluated only after this source observer requests a
    % real frame. One-dimensional comparisons share axes; higher-dimensional
    % reference fields use an independent Figure, retaining real geometry.
    properties (SetAccess=private)
        Session = []
    end
    properties (Access=private)
        Enabled
        Sample
        Layout
        FinalTime
        Clock
        LastFrame = -Inf
        Reference = []
        ReferenceLineWidth = 2
        ReferenceArtists = gobjects(0,1)
        Dimension
        PlotTimes = []
        NextNode = 1
        LastObservedTime = []
        PreviousSamples = []
    end
    methods
        function obj=LiveField(enabled,sample,name,dimension,finalTime,options)
            arguments
                enabled (1,1) logical
                sample (1,1) function_handle
                name (1,1) string
                dimension (1,1) double {mustBeMember(dimension,1:3)}
                finalTime (1,1) double
                options.reference = []
                options.referenceLineWidth (1,1) double {mustBeFinite,mustBePositive} = 2
                options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative} = []
            end
            assert(isempty(options.reference)||isa(options.reference,'function_handle')&&isscalar(options.reference), ...
                'mdemat:example:LiveReference','A live reference belongs to the explicitly executing example.');
            obj.Enabled=logical(enabled);obj.Sample=sample;obj.FinalTime=finalTime;obj.Clock=tic;
            obj.Reference=options.reference;obj.ReferenceLineWidth=options.referenceLineWidth;obj.Dimension=dimension;
            assert(all(diff(options.plotTimes)>0),'mdemat:example:PlotTimes','plotTimes must be strictly increasing.');
            obj.PlotTimes=options.plotTimes;
            modes=["1d","2d","points"];
            ids="NUMERIC";if ~isempty(obj.Reference)&&dimension==1,ids=["NUMERIC","REF"];end
            panel=struct('Mode',modes(dimension),'Field','U','ComponentId',1,'DatasetIds',ids);
            obj.Layout=struct('Name',string(name),'Size',[1,1],'Panels',panel);
            if ~isempty(obj.Reference)&&dimension>1
                referencePanel=panel;referencePanel.DatasetIds="REF";
                obj.Layout(2)=struct('Name',name+"_reference",'Size',[1,1],'Panels',referencePanel);
            end
        end
        function update(obj,event,value)
            if ~obj.Enabled||isempty(value)||~isstruct(value)||~isfield(value,'Time'),return;end
            control=mdemat.common.execution.currentControl();
            force=string(event.Kind)=="terminated"||value.Time>=obj.FinalTime|| ...
                ~isempty(control)&&control.StopRequested;
            reset=isfield(event,'Kind')&&strcmp(event.Kind,'prepared')|| ...
                ~isempty(obj.LastObservedTime)&&value.Time<obj.LastObservedTime;
            if reset,obj.NextNode=1;obj.PreviousSamples=[];obj.LastObservedTime=[];end
            if isempty(obj.PlotTimes)
                if ~force&&toc(obj.Clock)-obj.LastFrame<.125,return;end
                samples=obj.Sample(value);obj.renderSamples(samples,value.Time,"Accepted time",force);
            else
                % Same mathematical contract as MolScheme: interpolate only
                % physical samples with identical geometry; references are
                % evaluated at the requested time, not interpolated.
                current=obj.Sample(value);previous=obj.PreviousSamples;
                previousTime=obj.LastObservedTime;time=value.Time;
                while obj.NextNode<=numel(obj.PlotTimes)
                    requested=obj.PlotTimes(obj.NextNode);
                    tolerance=32*eps(max(abs(time),abs(requested)));
                    if requested>time&&(~(time>0&&requested>0)||requested-time>tolerance),break;end
                    samples=current;observed=time;title="Requested "+string(requested)+"; accepted endpoint";
                    same=~isempty(previous)&&isequaln(rmfield(previous,'Values'),rmfield(current,'Values'));
                    if same&&previousTime<time&&requested>previousTime&&requested<time
                        fraction=(requested-previousTime)/(time-previousTime);
                        samples.Values=(1-fraction)*previous.Values+fraction*current.Values;
                        observed=requested;title="Linear physical samples; supports ["+string(previousTime)+", "+string(time)+"]";
                    elseif same&&requested==previousTime
                        samples=previous;observed=previousTime;title="Initialized/accepted endpoint";
                    end
                    obj.renderSamples(samples,observed,title,true);obj.NextNode=obj.NextNode+1;
                end
                obj.PreviousSamples=current;obj.LastObservedTime=time;
            end
        end
        function close(obj)
            if ~isempty(obj.Session)&&isvalid(obj.Session),obj.Session.finalize(force=true);end
        end
    end
    methods (Access=private)
        function renderSamples(obj,samples,time,title,force)
            control=mdemat.common.execution.currentControl();
            datasets=struct('NUMERIC',struct('Type','numeric','Data',struct('U',samples)));
            if ~isempty(obj.Reference)
                if isfield(samples,'Coordinates'),X=samples.Coordinates;
                else
                    axes=samples.Axes;points=cell(size(axes));[points{:}]=ndgrid(axes{:});
                    X=zeros(numel(axes),numel(points{1}));
                    for k=1:numel(axes),X(k,:)=points{k}(:).';end
                end
                values=mdemat.custom.execution.previewReferenceValues(obj.Reference,X,time);
                assert(isequal(size(values),size(samples.Values)), ...
                    'mdemat:example:LiveReference','Reference values must match their physical display points and components.');
                reference=samples;reference.Values=values;
                datasets.REF=struct('Type','exact','Data',struct('U',reference));
            end
            if isempty(obj.Session)
                obj.Session=mdemat.utils.visual.Visualizer(obj.Layout);
                if ~isempty(control),control.addVisualization("live_"+obj.Layout(1).Name,obj.Session);end
            end
            obj.Session.render(datasets,time=time,title=title,drawMode="none");
            if ~isempty(obj.Reference)&&obj.Dimension==1&& ...
                    (isempty(obj.ReferenceArtists)||~all(isgraphics(obj.ReferenceArtists)))
                axes=obj.Session.Axes.(obj.Layout(1).Name){1};
                obj.ReferenceArtists=findall(axes,'Type','line','DisplayName','REF');
                set(obj.ReferenceArtists,'Color',[0,0,0],'LineWidth',obj.ReferenceLineWidth,'Tag','MdeMatReference');
                numeric=findall(axes,'Type','line','DisplayName','NUMERIC');set(numeric,'Tag','MdeMatNumeric');
            end
            if force,drawnow;else,drawnow limitrate;end
            obj.LastFrame=toc(obj.Clock);
        end
    end
end
