classdef ResultPlot < handle
    %RESULTPLOT Reuse one native Figure and its actual scalar-field artists.
    %   UPDATE consumes a complete MdeMat.resultFrame. The first frame uses
    %   the existing Visualizer/plotField geometry implementation. Subsequent
    %   frames with the same exact GeometryId update only CData/YData, title
    %   and limits. No field reconstruction, solver, axes or mesh generation
    %   occurs on that fast path. Curves preserve NaN gaps and DG cell edges.
    %   CLOSE releases only this resource's Figure, retaining one bounded
    %   latest frame for explicit SHOW. DELETE also releases that frame.
    properties (SetAccess=private)
        Figure = []
        Session = []
        Points (1,1) double = 0
        DisplayView (1,1) string = "auto"
        ScaleMode (1,1) string = "auto"
        Statistics (1,1) struct = struct('Updates',0,'GeometryBuilds',0, ...
            'ValueUpdates',0,'RenderSeconds',0,'FlushSeconds',0)
    end
    properties (Dependent,SetAccess=private)
        Figures
    end
    properties (Access=private)
        Axes = []
        Artist = []
        MeshArtist = []
        ReferenceArtists = gobjects(0,1)
        ReferenceIds = strings(0,1)
        ReferenceLegend = []
        GeometryId (1,1) string = ""
        ViewId (1,1) string = ""
        Mode (1,1) string = ""
        SampleGeometry = []
        CurveEdges = []
        CurveMarker (1,1) string = "none"
        Visible (1,1) string = "on"
        Style (1,1) struct
        LastFrame = []
        InUpdate (1,1) logical = false
        ClosePending (1,1) logical = false
        PendingView (1,1) logical = false
        PendingScale (1,1) logical = false
        ScaleYLimits = []
        ScaleColorLimits = []
        ScaleYTransform (1,1) string = ""
        AppliedView (1,1) string = ""
    end
    methods
        function obj=ResultPlot(options)
            arguments
                options.visible (1,1) string {mustBeMember(options.visible,["on","off"])} = string(get(groot,'DefaultFigureVisible'))
                options.style (1,1) struct = mdemat.utils.visual.plotStyle()
            end
            obj.Visible=options.visible;obj.Style=options.style;
        end
        function update(obj,frame,options)
            arguments
                obj
                frame (1,1) struct
                options.drawMode (1,1) string {mustBeMember(options.drawMode,["limitrate","none","flush"])} = "limitrate"
            end
            assert(~obj.InUpdate,'mdemat:experiment:PlotBusy','A native plot update is already active.');
            validateFrame(frame);data=frame.Data;
            % Prepare values before touching graphics. A malformed/unsupported
            % new sample cannot partially overwrite the last accepted view.
            [values,x,y]=displayValues(data,obj.Style);
            references=referenceCurves(data,obj.Style);
            scale="linear";if isfield(data,'Scale'),scale=string(data.Scale);end
            assert(isscalar(scale)&&ismember(scale,["linear","loglog","semilogy","semilogx"]), ...
                'mdemat:experiment:FrameScale','Unsupported curve scale.');
            obj.InUpdate=true;previous=get(groot,'CurrentFigure');
            guard=onCleanup(@()obj.finishUpdate(previous));
            clock=tic;
            reusable=isscalar(obj.Figure)&&isgraphics(obj.Figure,'figure')&& ...
                isscalar(obj.Axes)&&isgraphics(obj.Axes,'axes')&& ...
                isscalar(obj.Artist)&&isgraphics(obj.Artist)&&obj.GeometryId==string(frame.GeometryId);
            resetScale=~reusable||obj.ViewId~=string(frame.ViewId);
            if reusable&&~isempty(data.Samples)
                candidate=rmfield(data.Samples,'Values');
                assert(isequaln(candidate,obj.SampleGeometry), ...
                    'mdemat:experiment:FrameGeometry','A complete frame changed geometry without a new GeometryId.');
            end
            if ~reusable
                if ~isempty(data.Samples)
                    % Validate a new static geometry before releasing the
                    % previous accepted view. Reused geometry needs only its
                    % exact identity/shape and new value checks above.
                    mdemat.utils.visual.selectComponent(struct('NUMERIC',struct( ...
                        'Type','numeric','Data',struct('Value',data.Samples))),"Value",1);
                    dimension=sampleDimension(data.Samples);
                    if dimension==1&&isfield(data.Samples,'Connectivity')
                        assert(size(data.Samples.Connectivity,2)==2, ...
                            'mdemat:experiment:FrameGeometry','A line field requires cell edges.');
                    end
                end
                % Construct and validate the replacement before releasing
                % the accepted Figure. A backend failure must not erase it.
                candidate=mdemat.application.experiment.ResultPlot(visible=obj.Visible,style=obj.Style);
                candidateGuard=onCleanup(@()delete(candidate));
                candidate.build(frame,values,x,y);
                if isscalar(obj.Figure)&&isgraphics(obj.Figure,'figure'),candidate.Figure.Position=obj.Figure.Position;end
                obj.release();obj.adopt(candidate);
                clear candidateGuard
                obj.Statistics.GeometryBuilds=obj.Statistics.GeometryBuilds+1;
            else
                obj.applyValues(data,values,x,y);obj.Statistics.ValueUpdates=obj.Statistics.ValueUpdates+1;
                styleChanged=obj.ViewId~=string(frame.ViewId);
                if isfield(frame,'SeriesKey')
                    oldKey="";if isstruct(obj.LastFrame)&&isfield(obj.LastFrame,'SeriesKey'),oldKey=string(obj.LastFrame.SeriesKey);end
                    styleChanged=styleChanged||oldKey~=string(frame.SeriesKey);
                end
                oldReferences=0;
                if isstruct(obj.LastFrame)&&isfield(obj.LastFrame,'Data')&&isfield(obj.LastFrame.Data,'References')
                    oldReferences=numel(obj.LastFrame.Data.References);
                end
                styleChanged=styleChanged||oldReferences~=numel(references);
                if styleChanged&&ismember(obj.Mode,["curve","field1d"])
                    obj.applyCurveStyle(frame,x,y);
                end
            end
            obj.ViewId=string(frame.ViewId);
            primaryTag='MdeMatNumeric';if string(frame.Kind)=="reference",primaryTag='MdeMatReference';end
            if ~strcmp(obj.Artist.Tag,primaryTag),obj.Artist.Tag=primaryTag;end
            if ismember(obj.Mode,["curve","field1d"])
                xScale="linear";yScale="linear";
                if ismember(scale,["loglog","semilogx"])||obj.Style.LogX,xScale="log";end
                if ismember(scale,["loglog","semilogy"])||obj.Style.LogY,yScale="log";end
                if string(obj.Axes.XScale)~=xScale,obj.Axes.XScale=char(xScale);end
                if string(obj.Axes.YScale)~=yScale,obj.Axes.YScale=char(yScale);end
                obj.applyCurveLabels(data);
            end
            if isfield(data,'XLabel')&&strlength(string(data.XLabel))>0,obj.Axes.XLabel.String=char(data.XLabel);end
            if isfield(data,'YLabel')&&strlength(string(data.YLabel))>0,obj.Axes.YLabel.String=char(data.YLabel);end
            obj.Figure.Name=char(frame.Title);
            label=string(frame.Title);
            if ~isempty(data.Time),label=label+" · t="+string(data.Time);end
            if ~isequal(string(obj.Axes.Title.String),label),obj.Axes.Title.String=label;end
            obj.updateReferences(frame,references);
            obj.Points=pointCount(data);obj.LastFrame=frame;
            obj.applyView(values);
            obj.applyScale(values,resetScale);
            if ~reusable
                % A visible standalone figure is also a reference to its
                % renderer. UI callbacks and ordinary no-output calls do
                % not retain the returned Owner, so relying on the caller's
                % local variable makes the figure disappear on return.
                setappdata(obj.Figure,'MdeMatResultPlotOwner',obj);
            end
            obj.Statistics.Updates=obj.Statistics.Updates+1;
            obj.Statistics.RenderSeconds=obj.Statistics.RenderSeconds+toc(clock);
            flush=tic;
            switch options.drawMode
                case "limitrate",drawnow limitrate
                case "flush",drawnow
            end
            if isvalid(obj),obj.Statistics.FlushSeconds=obj.Statistics.FlushSeconds+toc(flush);end
        end
        function show(obj)
            obj.Visible="on";
            if isscalar(obj.Figure)&&isgraphics(obj.Figure,'figure')
                obj.Figure.Visible='on';figure(obj.Figure);
            elseif ~isempty(obj.LastFrame)
                obj.update(obj.LastFrame,drawMode="flush");
            end
        end
        function setView(obj,value)
            %SETVIEW Change only camera / physical-field surface projection.
            % The numerical data and their spatial coordinates are retained.
            arguments
                obj
                value (1,1) string {mustBeMember(value,["auto","surface","xy","xz","yz"])}
            end
            if obj.DisplayView==value,return;end
            obj.DisplayView=value;
            if obj.InUpdate,obj.PendingView=true;return;end
            if ~isscalar(obj.Axes)||~isgraphics(obj.Axes,'axes'),return;end
            values=[];
            if ~isempty(obj.LastFrame),values=displayValues(obj.LastFrame.Data,obj.Style);end
            obj.applyView(values);
        end
        function setScaleMode(obj,value)
            %SETSCALEMODE Choose per-frame or cumulative value limits.
            % AUTO is the native command-line default. EXPAND keeps the union
            % of genuine frames for visual comparison; a later value always
            % expands the domain instead of being clipped. Physical/time x
            % coordinates retain their native automatic limits in both modes.
            arguments
                obj
                value (1,1) string {mustBeMember(value,["auto","expand"])}
            end
            if obj.ScaleMode==value,return;end
            obj.ScaleMode=value;
            if obj.InUpdate,obj.PendingScale=true;return;end
            if isempty(obj.LastFrame)||~isscalar(obj.Axes)||~isgraphics(obj.Axes,'axes'),return;end
            obj.applyScale(displayValues(obj.LastFrame.Data,obj.Style),true);
        end
        function close(obj)
            if obj.InUpdate,obj.ClosePending=true;return;end
            obj.release();
        end
        function export(obj,file)
            arguments
                obj
                file (1,1) string
            end
            assert(isscalar(obj.Figure)&&isgraphics(obj.Figure,'figure'), ...
                'mdemat:experiment:PlotClosed','Open the plot before exporting it.');
            drawnow;exportgraphics(obj.Figure,file);
        end
        function value=get.Figures(obj)
            value=gobjects(0,1);if isscalar(obj.Figure)&&isgraphics(obj.Figure,'figure'),value=obj.Figure(:);end
        end
        function delete(obj)
            % Destruction may be reentrant through a drawnow callback. Delete
            % only the owned Figure directly if Visualizer is still rendering.
            obj.release();obj.LastFrame=[];
        end
    end
    methods (Access=private)
        function finishUpdate(obj,previous)
            if isempty(previous)||isgraphics(previous),set(groot,'CurrentFigure',previous);end
            if ~isvalid(obj),return;end
            obj.InUpdate=false;
            if obj.PendingView&&~obj.ClosePending&&isscalar(obj.Axes)&&isgraphics(obj.Axes,'axes')&&~isempty(obj.LastFrame)
                obj.PendingView=false;
                obj.applyView(displayValues(obj.LastFrame.Data,obj.Style));
            end
            if obj.PendingScale&&~obj.ClosePending&&isscalar(obj.Axes)&&isgraphics(obj.Axes,'axes')&&~isempty(obj.LastFrame)
                obj.PendingScale=false;
                obj.applyScale(displayValues(obj.LastFrame.Data,obj.Style),true);
            end
            if obj.ClosePending,obj.ClosePending=false;obj.close();end
        end
        function build(obj,frame,values,x,y)
            data=frame.Data;obj.GeometryId=string(frame.GeometryId);obj.ViewId=string(frame.ViewId);
            obj.SampleGeometry=[];obj.CurveEdges=[];obj.MeshArtist=[];
            if ~isempty(data.Samples)
                sample=data.Samples;obj.SampleGeometry=rmfield(sample,'Values');
                dimension=sampleDimension(sample);
                if dimension==1
                    obj.Mode="field1d";
                    if isfield(sample,'Axes')
                        x=sample.Axes{1};
                    else
                        x=sample.Coordinates(1,:);
                    end
                    if isfield(sample,'Connectivity')&&string(frame.Kind)~="profile"
                        obj.CurveEdges=sample.Connectivity;
                        assert(size(obj.CurveEdges,2)==2,'mdemat:experiment:FrameGeometry','A line field requires cell edges.');
                        [x,y]=edgeValues(x,values,obj.CurveEdges);
                    else
                        y=values;
                    end
                    obj.createCurve(frame,x,y,false);
                    xlabel(obj.Axes,'x');ylabel(obj.Axes,'u');
                    if isfield(sample,'Mesh')
                        locations=sample.Mesh.Coordinates(1,:);base=meshBaseline(values);
                        obj.MeshArtist=line(obj.Axes,locations,base*ones(size(locations)), ...
                            'LineStyle','none','Marker','|','Color',[.3,.3,.3], ...
                            'HandleVisibility','off','HitTest','off','Tag','MdeMatMesh');
                    end
                else
                    obj.Mode="spatial";
                    mode="points";
                    if dimension==2&&(isfield(sample,'Axes')||isfield(sample,'Connectivity')),mode="2d";end
                    panel=struct('Mode',mode,'Field',"Value",'ComponentId',1,'DatasetIds',"NUMERIC");
                    obj.Session=mdemat.utils.visual.Visualizer( ...
                        struct('Name',"resultView",'Size',[1,1],'Panels',panel),visible=obj.Visible,style=obj.Style);
                    obj.Session.render(struct('NUMERIC',struct('Type','numeric','Data',struct('Value',sample))), ...
                        title="",drawMode="none");
                    obj.Figure=obj.Session.getFigure("resultView");obj.Axes=obj.Session.Axes.resultView{1};
                    candidates=obj.Axes.Children;selected=gobjects(0,1);
                    for candidate=reshape(candidates,1,[])
                        if isappdata(candidate,'MdeMatFieldBinding'),selected(end+1,1)=candidate;end %#ok<AGROW>
                    end
                    assert(isscalar(selected),'mdemat:experiment:PlotArtists','One scalar field artist is required.');
                    obj.Artist=selected;obj.MeshArtist=findall(obj.Axes,'Tag','MdeMatMesh');
                end
            else
                obj.Mode="curve";obj.createCurve(frame,x,y,data.Stem);
                if data.Phase
                    xlabel(obj.Axes,'u_1');ylabel(obj.Axes,'u_2');
                elseif ismember(string(frame.Kind),["trajectory","trajectoryError","accepted"])
                    xlabel(obj.Axes,'t');ylabel(obj.Axes,'u');
                else
                    xlabel(obj.Axes,'x');ylabel(obj.Axes,'value');
                end
            end
            obj.Axes.Title.Interpreter='none';
            mdemat.utils.visual.applyAxesStyle(obj.Axes,obj.Style);
        end
        function createCurve(obj,frame,x,y,stemPlot)
            obj.Figure=mdemat.utils.visual.createFigure(name=string(frame.Title),visible=obj.Visible);
            obj.Axes=axes('Parent',obj.Figure,'FontSize',obj.Style.FontSize);
            attributes=obj.curveAttributes(frame);
            obj.CurveMarker=string(attributes.Marker);
            if stemPlot
                attributes.LineStyle='-';
                attributes.Marker=obj.Style.ScatterScheme{1};
                obj.CurveMarker=string(attributes.Marker);
                styleArgs=namedargs2cell(attributes);
                obj.Artist=stem(obj.Axes,x,y,styleArgs{:});
            else
                if obj.CurveMarker=="none"&&nnz(isfinite(x)&isfinite(y))==1
                    attributes.Marker='.';
                end
                styleArgs=namedargs2cell(attributes);
                obj.Artist=line(obj.Axes,x,y,styleArgs{:});
            end
            obj.Artist.Tag='MdeMatNumeric';
        end
        function attributes=curveAttributes(obj,frame)
            kind="line";key="";
            if obj.Mode=="field1d"&&string(frame.Kind)~="profile",kind="scatter";
            elseif isfield(frame,'SeriesKey'),key=string(frame.SeriesKey);end
            attributes=mdemat.utils.visual.curveStyle(obj.Style,key=key,kind=kind);
            if obj.Mode=="field1d"&&isfield(frame.Data,'References')
                for reference=frame.Data.References
                    if isfield(reference,'NumericStyle')&&~isempty(fieldnames(reference.NumericStyle))
                        for name=fieldnames(reference.NumericStyle).'
                            attributes.(name{1})=reference.NumericStyle.(name{1});
                        end
                        break;
                    end
                end
            end
            if string(frame.Kind)=="table",attributes.Marker=obj.Style.ScatterScheme{1};end
        end
        function applyCurveStyle(obj,frame,x,y)
            attributes=obj.curveAttributes(frame);obj.CurveMarker=string(attributes.Marker);
            if obj.CurveMarker=="none"&&nnz(isfinite(x)&isfinite(y))==1,attributes.Marker='.';end
            if isgraphics(obj.Artist,'stem')
                attributes.LineStyle='-';attributes.Marker=obj.Style.ScatterScheme{1};
                obj.CurveMarker=string(attributes.Marker);
            end
            for key=fieldnames(attributes).'
                if ~isequaln(obj.Artist.(key{1}),attributes.(key{1})),obj.Artist.(key{1})=attributes.(key{1});end
            end
        end
        function updateReferences(obj,frame,references)
            if ~ismember(obj.Mode,["curve","field1d"]),references=references([]);end
            ids=string({references.Id}).';
            stale=~ismember(obj.ReferenceIds,ids);
            delete(obj.ReferenceArtists(stale&isgraphics(obj.ReferenceArtists)));
            obj.ReferenceArtists(stale)=[];obj.ReferenceIds(stale)=[];
            changed=any(stale);handles=gobjects(numel(references),1);
            for k=1:numel(references)
                value=references(k);index=find(obj.ReferenceIds==value.Id,1);
                if isempty(index)
                    index=numel(obj.ReferenceIds)+1;obj.ReferenceIds(index,1)=value.Id;
                    obj.ReferenceArtists(index,1)=gobjects(1);changed=true;
                end
                artist=obj.ReferenceArtists(index);
                if ~isgraphics(artist,'line')
                    args=namedargs2cell(value.Style);
                    artist=line(obj.Axes,value.X,value.Y,args{:},'DisplayName',char(value.Label), ...
                        'Tag','MdeMatReference');obj.ReferenceArtists(index)=artist;changed=true;
                else
                    artist.XData=value.X;artist.YData=value.Y;
                    if string(artist.DisplayName)~=value.Label,artist.DisplayName=char(value.Label);changed=true;end
                    for key=fieldnames(value.Style).'
                        if ~isequaln(artist.(key{1}),value.Style.(key{1})),artist.(key{1})=value.Style.(key{1});end
                    end
                end
                handles(k)=artist;
            end
            if isempty(references)
                if isscalar(obj.ReferenceLegend)&&isgraphics(obj.ReferenceLegend),delete(obj.ReferenceLegend);end
                obj.ReferenceLegend=[];return;
            end
            numericName="Numerical solution";
            if isfield(frame,'SeriesKey')&&strlength(string(frame.SeriesKey))>0,numericName=string(frame.SeriesKey);end
            if string(obj.Artist.DisplayName)~=numericName,obj.Artist.DisplayName=char(numericName);changed=true;end
            if changed||~isscalar(obj.ReferenceLegend)||~isgraphics(obj.ReferenceLegend)
                obj.ReferenceLegend=legend(obj.Axes,[obj.Artist;handles],'Location',char(obj.Style.LegendLocation), ...
                    'Interpreter','none','AutoUpdate','off');
                obj.ReferenceLegend.FontSize=obj.Style.LegendFontSize;
            end
        end
        function adopt(obj,candidate)
            obj.Figure=candidate.Figure;obj.Session=candidate.Session;
            obj.Axes=candidate.Axes;obj.Artist=candidate.Artist;obj.MeshArtist=candidate.MeshArtist;
            obj.GeometryId=candidate.GeometryId;obj.ViewId=candidate.ViewId;obj.Mode=candidate.Mode;
            obj.SampleGeometry=candidate.SampleGeometry;obj.CurveEdges=candidate.CurveEdges;
            obj.CurveMarker=candidate.CurveMarker;
            obj.ReferenceArtists=candidate.ReferenceArtists;obj.ReferenceIds=candidate.ReferenceIds;
            obj.ReferenceLegend=candidate.ReferenceLegend;
            candidate.ReferenceArtists=gobjects(0,1);candidate.ReferenceIds=strings(0,1);candidate.ReferenceLegend=[];
            obj.AppliedView="";
            candidate.Figure=[];candidate.Session=[];candidate.Axes=[];candidate.Artist=[];candidate.MeshArtist=[];
        end
        function applyView(obj,values)
            if ~isscalar(obj.Axes)||~isgraphics(obj.Axes,'axes'),return;end
            dimension=1;
            if ~isempty(obj.SampleGeometry),dimension=sampleDimension(obj.SampleGeometry);end
            if dimension==2&&obj.Mode=="spatial"&& ...
                    (obj.DisplayView=="surface"||obj.AppliedView=="surface")
                % Raise a two-dimensional scalar field only for a surface
                % display. In three dimensions z remains a physical axis.
                z=zeros(size(values));if obj.DisplayView=="surface",z=values;end
                if isgraphics(obj.Artist,'surface')
                    obj.Artist.ZData=reshape(z,size(obj.Artist.CData));
                elseif isgraphics(obj.Artist,'patch')
                    vertices=obj.Artist.Vertices;vertices(:,3)=z(:);obj.Artist.Vertices=vertices;
                end
                if obj.DisplayView=="surface",obj.Axes.ZLabel.String='solution value';
                else,obj.Axes.ZLabel.String='';end
            end
            if obj.AppliedView==obj.DisplayView,return;end
            switch obj.DisplayView
                case "surface",if dimension>=2,view(obj.Axes,3);else,view(obj.Axes,2);end
                case "xy",view(obj.Axes,0,90);
                case "xz",if dimension>=2,view(obj.Axes,0,0);end
                case "yz",if dimension>=2,view(obj.Axes,90,0);end
                otherwise
                    if dimension==3,view(obj.Axes,3);else,view(obj.Axes,2);end
            end
            obj.AppliedView=obj.DisplayView;
        end
        function applyScale(obj,values,reset)
            if ~isscalar(obj.Axes)||~isgraphics(obj.Axes,'axes'),return;end
            if reset
                obj.ScaleYLimits=[];obj.ScaleColorLimits=[];obj.ScaleYTransform="";
            end
            if obj.Mode=="spatial"
                limits=colorRange(values,obj.Style);
                if isempty(limits),return;end
                if obj.ScaleMode=="expand"
                    limits=rangeUnion(obj.ScaleColorLimits,limits);
                    obj.ScaleColorLimits=limits;
                end
                if ~isequal(obj.Axes.CLim,limits),obj.Axes.CLim=limits;end
            else
                % Let MATLAB determine valid linear/log limits from all
                % current numerical/reference artists, including NaN gaps.
                % Taking their union avoids inventing a second limit policy.
                if string(obj.Axes.YLimMode)~="auto",obj.Axes.YLimMode='auto';end
                if obj.ScaleMode=="expand"
                    transform=string(obj.Axes.YScale);
                    if obj.ScaleYTransform~=transform,obj.ScaleYLimits=[];end
                    limits=rangeUnion(obj.ScaleYLimits,obj.Axes.YLim);
                    obj.ScaleYLimits=limits;obj.ScaleYTransform=transform;
                    obj.Axes.YLim=limits;
                end
            end
        end
        function applyValues(obj,data,values,x,y)
            switch obj.Mode
                case "field1d"
                    if ~isempty(obj.CurveEdges)
                        if isfield(data.Samples,'Axes'),nodes=data.Samples.Axes{1};else,nodes=data.Samples.Coordinates(1,:);end
                        [~,y]=edgeValues(nodes,values,obj.CurveEdges);
                    else
                        y=values;
                    end
                    obj.Artist.YData=y;
                    if ~isempty(obj.MeshArtist)&&all(isgraphics(obj.MeshArtist))
                        obj.MeshArtist.YData=meshBaseline(values)*ones(size(obj.MeshArtist.XData));
                    end
                case "spatial"
                    if isgraphics(obj.Artist,'surface')
                        assert(numel(values)==numel(obj.Artist.CData),'mdemat:experiment:FrameValues','Sample count changed without geometry.');
                        obj.Artist.CData=reshape(values,size(obj.Artist.CData));
                    elseif isgraphics(obj.Artist,'patch')
                        assert(numel(values)==size(obj.Artist.Vertices,1),'mdemat:experiment:FrameValues','Sample count changed without geometry.');
                        obj.Artist.FaceVertexCData=values(:);
                    else
                        obj.Artist.CData=values(:);
                    end
                case "curve"
                    obj.Artist.XData=x;obj.Artist.YData=y;
                    if isgraphics(obj.Artist,'line')
                        marker=obj.CurveMarker;
                        if marker=="none"&&nnz(isfinite(x)&isfinite(y))==1,marker=".";end
                        obj.Artist.Marker=char(marker);
                    end
            end
        end
        function applyCurveLabels(obj,data)
            labels=[];if isfield(data,'XTickLabels'),labels=data.XTickLabels;end
            if isempty(labels)
                if string(obj.Axes.XTickMode)~="auto",obj.Axes.XTickMode='auto';end
                if string(obj.Axes.XTickLabelMode)~="auto",obj.Axes.XTickLabelMode='auto';end
                return;
            end
            ticks=data.X;if isfield(data,'XTicks'),ticks=data.XTicks;end
            assert(isnumeric(ticks)&&isreal(ticks)&&isvector(ticks)&& ...
                numel(ticks)==numel(labels)&&all(isfinite(ticks)), ...
                'mdemat:experiment:FrameLabels','Each category requires one finite tick position.');
            obj.Axes.XTick=ticks(:).';obj.Axes.XTickLabel=cellstr(string(labels(:)));
        end
        function release(obj)
            % Remove the figure-to-owner reference before destroying either
            % resource. A user may also delete the figure directly; native
            % graphics are already releasing its children in that case.
            hasFigure=isscalar(obj.Figure)&&isgraphics(obj.Figure,'figure');
            deletingFigure=hasFigure&&strcmp(obj.Figure.BeingDeleted,'on');
            if hasFigure&&isappdata(obj.Figure,'MdeMatResultPlotOwner')
                owner=getappdata(obj.Figure,'MdeMatResultPlotOwner');
                if isequal(owner,obj),rmappdata(obj.Figure,'MdeMatResultPlotOwner');end
            end
            if deletingFigure
                obj.Figure=[];obj.Session=[];obj.Axes=[];obj.Artist=[];obj.MeshArtist=[];
                obj.GeometryId="";obj.SampleGeometry=[];obj.CurveEdges=[];obj.AppliedView="";
                obj.ScaleYLimits=[];obj.ScaleColorLimits=[];obj.ScaleYTransform="";
                obj.ReferenceArtists=gobjects(0,1);obj.ReferenceIds=strings(0,1);obj.ReferenceLegend=[];
                return;
            end
            if ~isempty(obj.Session)&&isvalid(obj.Session)
                if obj.Session.InRender
                    if hasFigure,delete(obj.Figure);end
                else
                    obj.Session.finalize(force=true);
                end
            elseif hasFigure
                delete(obj.Figure);
            end
            obj.Figure=[];obj.Session=[];obj.Axes=[];obj.Artist=[];obj.MeshArtist=[];
            obj.GeometryId="";obj.SampleGeometry=[];obj.CurveEdges=[];
            obj.ScaleYLimits=[];obj.ScaleColorLimits=[];obj.ScaleYTransform="";
            obj.ReferenceArtists=gobjects(0,1);obj.ReferenceIds=strings(0,1);obj.ReferenceLegend=[];
            obj.AppliedView="";
        end
    end
end

function validateFrame(frame)
required={'Schema','Version','Sequence','ViewId','Title','Kind','Note','GeometryId','Data'};
assert(all(isfield(frame,required))&&string(frame.Schema)=="MdeMat.resultFrame"&& ...
    string(frame.Version)=="1.0.0"&&isstruct(frame.Data)&&isscalar(frame.Data), ...
    'mdemat:experiment:ResultFrame','Use a complete resultFrame record.');
validateattributes(frame.Sequence,{'numeric'},{'scalar','real','finite','integer','nonnegative'});
assert(ischar(frame.GeometryId)||isstring(frame.GeometryId)&&isscalar(frame.GeometryId), ...
    'mdemat:experiment:FrameGeometry','A frame requires its exact geometry identity.');
assert(~isempty(regexp(char(frame.GeometryId),'^[a-f0-9]{64}$','once')), ...
    'mdemat:experiment:FrameGeometry','A frame requires its exact geometry identity.');
assert(all(isfield(frame.Data,{'Samples','X','Y','Time','Phase','Stem'})), ...
    'mdemat:experiment:ResultFrame','The physical display payload is incomplete.');
end
function [values,x,y]=displayValues(data,style)
values=[];x=[];y=[];
if ~isempty(data.Samples)
    sample=data.Samples;
    assert(isstruct(sample)&&isscalar(sample)&&all(isfield(sample,{'Values','ComponentIds'}))&& ...
        isnumeric(sample.Values)&&size(sample.Values,1)==1&& ...
        isnumeric(sample.ComponentIds)&&isscalar(sample.ComponentIds)&&sample.ComponentIds==1, ...
        'mdemat:experiment:FrameValues','A scalar physical field requires one labelled row.');
    values=sample.Values;
    if isfield(sample,'Axes')
        assert(iscell(sample.Axes),'mdemat:experiment:FrameGeometry','Tensor coordinates require their actual axes.');
        count=prod(cellfun(@numel,sample.Axes));
    elseif isfield(sample,'Coordinates')
        count=size(sample.Coordinates,2);
    else
        error('mdemat:experiment:FrameGeometry','A physical field requires its coordinates.');
    end
    assert(size(values,2)==count,'mdemat:experiment:FrameValues', ...
        'Every physical display coordinate requires one selected value.');
    if ~isreal(values)
        switch string(style.ComplexDisplay)
            case "real",values=real(values);
            case "imag",values=imag(values);
            case "abs",values=abs(values);
            case "phase",values=angle(values);
            otherwise,error('mdemat:tools:visual:ComplexDisplayRequired','Choose an explicit complex display.');
        end
    end
    values=full(values);
    assert(~any(isinf(values)),'mdemat:tools:visual:InfiniteValues','Infinite field values are not display samples.');
else
    x=data.X(:);y=data.Y(:);
    assert(isnumeric(x)&&isreal(x)&&isnumeric(y)&&isreal(y)&&numel(x)==numel(y)&& ...
        any(isfinite(x)&isfinite(y)),'mdemat:experiment:FrameValues','A curve requires aligned finite samples.');
    % Keep missing sample gaps; never reconnect points across a discarded NaN.
    invalid=~isfinite(x)|~isfinite(y);x(invalid)=NaN;y(invalid)=NaN;
end
end
function n=pointCount(data)
if isempty(data.Samples),n=numel(data.Y);else,n=size(data.Samples.Values,2);end
end
function dimension=sampleDimension(sample)
if isfield(sample,'Axes'),dimension=numel(sample.Axes);else,dimension=size(sample.Coordinates,1);end
assert(ismember(dimension,1:3),'mdemat:experiment:PlotDimension','A physical slice or projection is required above three dimensions.');
end
function [x,y]=edgeValues(nodes,values,edges)
x=[reshape(nodes(edges.'),2,[]);nan(1,size(edges,1))];
y=[reshape(values(edges.'),2,[]);nan(1,size(edges,1))];x=x(:);y=y(:);
end
function lower=meshBaseline(values)
finite=values(isfinite(values));if isempty(finite),lower=0;return;end
lower=min(finite);scale=max(abs(finite));width=max(finite)-lower;
if ~isfinite(width),width=scale;end
lower=max(-realmax,lower-max([.04*width,eps(scale),.01]));
end
function limits=colorRange(values,style)
finite=double(values(isfinite(values)));limits=[];if isempty(finite),return;end
range=[min(finite),max(finite)];
if style.SymmetricColorLimits&&range(1)<0&&range(2)>0
    limits=[-max(abs(range)),max(abs(range))];return
end
scale=max(abs(range));width=range(2)-range(1);if ~isfinite(width),width=scale;end
padding=style.ColorPadding*width;
if padding==0,padding=max([style.ColorPadding*scale,eps(scale),.1]);end
limits=[max(-realmax,range(1)-padding),min(realmax,range(2)+padding)];
end

function limits=rangeUnion(previous,current)
if isempty(previous),limits=current;else,limits=[min(previous(1),current(1)),max(previous(2),current(2))];end
end

function curves=referenceCurves(data,style)
curves=struct('Id',{},'Label',{},'X',{},'Y',{},'Style',{});
if ~isfield(data,'References')||isempty(data.References),return;end
packets=data.References;
assert(isstruct(packets)&&isvector(packets), ...
    'mdemat:experiment:ReferenceFrame','References must be a plain numerical record vector.');
ids=strings(0,1);
for k=1:numel(packets)
    packet=packets(k);
    if ~isfield(packet,'Style'),packet.Style=struct();end
    assert(all(isfield(packet,{'Id','Label','Kind','Time','Samples','X','Y','Style'}))&& ...
        mdemat.utils.base.isPlainValue(packet)&&isscalar(string(packet.Id))&& ...
        isscalar(string(packet.Label))&&~ismember(string(packet.Id),ids), ...
        'mdemat:experiment:ReferenceFrame','Reference labels, identities and values must be explicit and unique.');
    ids(end+1,1)=string(packet.Id); %#ok<AGROW>
    same=isempty(packet.Time)&&isempty(data.Time);
    if isnumeric(packet.Time)&&isreal(packet.Time)&&isscalar(packet.Time)&&isfinite(packet.Time)&& ...
            isnumeric(data.Time)&&isreal(data.Time)&&isscalar(data.Time)&&isfinite(data.Time)
        if packet.Time==0||data.Time==0
            same=packet.Time==data.Time;
        else
            same=abs(packet.Time-data.Time)<=32*eps(max([abs(packet.Time),abs(data.Time)]));
        end
    end
    assert(same,'mdemat:experiment:ReferenceTime','Reference and numerical values must represent the same accepted time.');
    if ~isempty(packet.Samples)&&sampleDimension(packet.Samples)>1,continue;end
    value=struct('Samples',packet.Samples,'X',packet.X,'Y',packet.Y);
    [values,x,y]=displayValues(value,style);
    if ~isempty(packet.Samples)
        if isfield(packet.Samples,'Axes'),x=packet.Samples.Axes{1};else,x=packet.Samples.Coordinates(1,:);end
        y=values;
        if isfield(packet.Samples,'Connectivity'),[x,y]=edgeValues(x,y,packet.Samples.Connectivity);end
    end
    if isfield(packet,'NumericStyle')
        assert(isstruct(packet.NumericStyle)&&isscalar(packet.NumericStyle)&& ...
            all(ismember(fieldnames(packet.NumericStyle),{'Color','LineStyle','Marker','LineWidth'})), ...
            'mdemat:experiment:ReferenceStyle','A numerical curve override may contain native curve properties only.');
        numeric=mdemat.utils.visual.curveStyle(style,kind="scatter");
        for name=fieldnames(packet.NumericStyle).',numeric.(name{1})=packet.NumericStyle.(name{1});end
        validateCurveStyle(numeric);
    end
    attributes=mdemat.utils.visual.curveStyle(style);
    attributes.Color=[0,0,0];attributes.Marker='none';
    if k>1,attributes.LineStyle='--';end
    assert(isstruct(packet.Style)&&isscalar(packet.Style)&& ...
        all(ismember(fieldnames(packet.Style),fieldnames(attributes))), ...
        'mdemat:experiment:ReferenceStyle','Reference styles may contain native curve properties only.');
    for key=fieldnames(packet.Style).',attributes.(key{1})=packet.Style.(key{1});end
    validateCurveStyle(attributes);
    curves(end+1)=struct('Id',string(packet.Id),'Label',string(packet.Label), ...
        'X',x(:),'Y',y(:),'Style',attributes); %#ok<AGROW>
end
end

function validateCurveStyle(value)
validateattributes(value.LineWidth,{'numeric'},{'scalar','finite','positive'});
assert((ischar(value.LineStyle)||isstring(value.LineStyle)&&isscalar(value.LineStyle))&& ...
    ismember(string(value.LineStyle),["-","--",":","-.","none"])&& ...
    (ischar(value.Marker)||isstring(value.Marker)&&isscalar(value.Marker))&& ...
    ismember(string(value.Marker),["none",".","o","s","square","^","v","d","diamond", ...
    "x","+","p","pentagram","h","hexagram","*","<",">","|","_"]), ...
    'mdemat:experiment:ReferenceStyle','Reference line or marker style is invalid.');
color=value.Color;
text=(ischar(color)||isstring(color)&&isscalar(color));
validText=false;
if text
    validText=ismember(string(color),["r","g","b","c","m","y","k","w", ...
        "red","green","blue","cyan","magenta","yellow","black","white"])|| ...
        ~isempty(regexp(char(color),'^#[0-9a-fA-F]{6}$','once'));
end
assert((isnumeric(color)&&isreal(color)&&isequal(size(color),[1,3])&& ...
    all(isfinite(color))&&all(color>=0)&&all(color<=1))||validText, ...
    'mdemat:experiment:ReferenceStyle','Reference colors must be native color text or RGB triples.');
end
