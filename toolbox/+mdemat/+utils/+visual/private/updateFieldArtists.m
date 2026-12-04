function updated=updateFieldArtists(axes,artists,datasets,panel,style)
%UPDATEFIELDARTISTS Reuse only an exact built-in field/geometry/style binding.
%   Changes to geometry, component identity, style or live graphics cause the
%   owning Visualizer to rebuild. Arbitrary RenderFn callbacks never use this
%   path. Candidate values are prepared before any graphics mutation.
updated=false;
if isempty(artists)||any(~isgraphics(artists)),return;end
if panel.Mode=="3d",return;end % Native slice ownership stays on its full path.
group=mdemat.utils.visual.selectComponent(datasets,panel.Field,panel.ComponentId,datasetIds=panel.DatasetIds);
ids=string(fieldnames(group));dataArtists=gobjects(0,1);bindings=cell(0,1);
for k=1:numel(artists)
    if isappdata(artists(k),'MdeMatFieldBinding')
        binding=getappdata(artists(k),'MdeMatFieldBinding');
        if ~isstruct(binding)||~isscalar(binding)||~all(isfield(binding, ...
                {'DatasetId','DatasetType','Field','ComponentId','Mode','Geometry','Style'})),return;end
        if ~isstring(binding.DatasetId)||~isscalar(binding.DatasetId)|| ...
                ismissing(binding.DatasetId)||~isvarname(char(binding.DatasetId)),return;end
        dataArtists(end+1,1)=artists(k); %#ok<AGROW>
        bindings{end+1,1}=binding; %#ok<AGROW>
    end
end
if isempty(dataArtists)||numel(dataArtists)~=numel(ids),return;end
actual=strings(numel(bindings),1);
for k=1:numel(bindings),actual(k)=bindings{k}.DatasetId;end
if ~isequal(sort(actual(:)),sort(ids(:))),return;end
updates=cell(size(bindings));limits=[Inf,-Inf];
for k=1:numel(bindings)
    binding=bindings{k};id=char(binding.DatasetId);
    if ~isfield(group,id)||~any(ancestor(dataArtists(k),'axes')==axes(:)),return;end
    entry=group.(id);view=entry.Data.(panel.Field);
    if ~isequaln(binding.Geometry,rmfield(view,'Values'))|| ...
            ~isequaln(binding.Style,style)||~isequal(binding.Mode,panel.Mode)|| ...
            ~isequal(binding.Field,panel.Field)||~isequal(binding.ComponentId,panel.ComponentId)|| ...
            ~isequal(string(binding.DatasetType),string(entry.Type))
        return
    end
    values=fieldDisplayValues(view.Values,style.ComplexDisplay);
    finite=values(isfinite(values));
    if ~isempty(finite),limits=[min(limits(1),min(finite)),max(limits(2),max(finite))];end
    switch panel.Mode
        case '1d'
            if isfield(view,'Connectivity')&&~strcmp(dataArtists(k).LineStyle,'none')
                edges=view.Connectivity;
                values=[reshape(values(edges.'),2,[]);nan(1,size(edges,1))];
            end
            updates{k}={'YData',values(:)};
        case '2d'
            if isgraphics(dataArtists(k),'surface')
                updates{k}={'CData',reshape(values,size(dataArtists(k).CData))};
            elseif isgraphics(dataArtists(k),'patch')
                updates{k}={'FaceVertexCData',values(:)};
            else
                updates{k}={'CData',values(:)};
            end
        case 'points'
            if isfield(view,'Axes'),dimension=numel(view.Axes);else,dimension=size(view.Coordinates,1);end
            if dimension==1,updates{k}={'YData',values};else,updates{k}={'CData',values(:)};end
        case 'slice1d'
            if isfield(view,'Coordinates')
                if ~isappdata(dataArtists(k),'MdeMatSliceWeights'),return;end
                weights=getappdata(dataArtists(k),'MdeMatSliceWeights');
                y=(weights*values(:)).';y(isnan(dataArtists(k).XData))=NaN;
                updates{k}={'YData',y};
                continue
            end
            coordinates=view.Axes;shape=cellfun(@numel,coordinates);u=reshape(values,shape);
            for d=1:numel(coordinates)
                if coordinates{d}(1)>coordinates{d}(end),coordinates{d}=flip(coordinates{d});u=flip(u,d);end
            end
            lower=cellfun(@(a)a(1),coordinates);upper=cellfun(@(a)a(end),coordinates);
            points=lower(:)+(upper(:)-lower(:))*linspace(0,1,style.SlicePoints);
            queries=num2cell(points,2);updates{k}={'YData',interpn(coordinates{:},u,queries{:},'linear')};
        otherwise,return
    end
end
for k=1:numel(dataArtists),set(dataArtists(k),updates{k}{:});end
if any(panel.Mode==["2d","points"])&&all(isfinite(limits))
    bounds=fieldColorRange(limits,style);
    for ax=axes(:).',if ~isequal(ax.CLim,bounds),ax.CLim=bounds;end,end
end
updated=true;
end
