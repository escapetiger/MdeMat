function styleMethodFigures(figures,methods,options)
%STYLEMETHODFIGURES Normalize owned multi-method research figures once.
% Actual method labels select the same curveStyle key as the live GUI.
% Exact/reference curves, initial markers and other data are untouched. No
% global figures are found: callers supply only their own explicit windows.
arguments
    figures
    methods (1,:) string
    options.style (1,1) struct = mdemat.utils.visual.plotStyle()
    options.convergence (1,1) logical = false
end
methods=unique(methods,'stable');[~,order]=sort(strlength(methods),'descend');
methods=methods(order);
for figure=reshape(figures,1,[])
    if ~isgraphics(figure,'figure'),continue;end
    axes=findall(figure,'Type','axes');
    if ~isempty(axes),mdemat.utils.visual.applyAxesStyle(axes,options.style);end
    artists=findall(axes,'Type','line');
    for artist=reshape(artists,1,[])
        name=string(artist.DisplayName);
        for method=methods
            if name~=method&&~startsWith(name,method+" (")&&~startsWith(name,method+" / dt=")
                continue;
            end
            attributes=mdemat.utils.visual.curveStyle(options.style,key=lower(method));
            % A discrete work/precision point remains a point, not a line
            % through unrelated methods. Convergence samples have markers.
            if string(artist.LineStyle)=="none"
                attributes.LineStyle='none';attributes.Marker=artist.Marker;
            elseif options.convergence
                attributes.Marker=options.style.ScatterScheme{1};
            end
            for key=fieldnames(attributes).',artist.(key{1})=attributes.(key{1});end
            break;
        end
    end
end
end
