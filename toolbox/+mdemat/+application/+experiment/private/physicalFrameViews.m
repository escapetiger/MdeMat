function [views,selected]=physicalFrameViews(result,definition,requested)
%PHYSICALFRAMEVIEWS Select one declared real field without changing variables.
presentation=mdemat.application.experiment.resultPresentation(result,definition);
views=presentation.Views;selected=[];
if isempty(views),return;end
views=views(ismember([views.Kind],["fem","fdm","kinetic","trajectory", ...
    "trajectoryError","phase","accepted","profile","profileError","reference"]));
if isempty(views),return;end
selected=find(string({views.Id})==requested,1);
if isempty(selected)&&strlength(requested)==0
    selected=1;
    if isfield(presentation,'DefaultViews')
        preferred=find(ismember(string({views.Id}),string(presentation.DefaultViews)),1);
        if ~isempty(preferred),selected=preferred;end
    end
end
end
