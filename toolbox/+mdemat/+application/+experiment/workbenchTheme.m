function theme=workbenchTheme()
%WORKBENCHTHEME Restrained paper, ink and mineral accents for scientific work.
% Fonts are selected once per process. No graphics-root default is changed.
persistent selected
if isempty(selected)
    fonts=string(listfonts);
    selected=struct('Paper',[.957,.961,.953],'Panel',[.995,.996,.990], ...
        'Ink',[.14,.20,.20],'Muted',[.39,.45,.44], ...
        'Qing',[.10,.35,.33],'QingWash',[.89,.94,.92], ...
        'Zhu',[.64,.19,.14],'ZhuWash',[.98,.92,.89], ...
        'Line',[.80,.84,.81],'Gold',[.57,.43,.25], ...
        'BodyFont',choose(fonts,["Segoe UI","Inter","Helvetica Neue","Arial"]), ...
        'HeadingFont',choose(fonts,["Segoe UI","Inter","Helvetica Neue","Arial"]), ...
        'CodeFont',choose(fonts,["Cascadia Code","Consolas","DejaVu Sans Mono","Monospaced"]));
end
theme=selected;
end

function font=choose(available,candidates)
font=candidates(end);
for candidate=candidates
    match=find(strcmpi(available,candidate),1);
    if ~isempty(match),font=available(match);return;end
end
end
