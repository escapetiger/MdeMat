classdef OptionEditor < handle
    %OPTIONEDITOR Typed, source-aware controls for one flat options record.
    % The editor owns UI resources only. It never reads a configuration file,
    % executes an experiment, installs a timer or infers intent from equality.
    % Editing creates an explicit value; Reset restores file/default inheritance.
    properties (SetAccess=private)
        Panel
        ScrollContainer
        Names string = strings(1,0)
        VisibleNames string = strings(1,0)
        SelectedName (1,1) string = ""
        ChangedKey (1,1) string = ""
    end
    properties
        ChangedFcn = []
    end
    properties (Access=private)
        Grid
        LayoutHost = []
        Definition struct = struct()
        Explicit struct = struct()
        Effective struct = struct()
        Inherited struct = struct()
        Origins struct = struct()
        RawDraft struct = struct()
        Errors struct = struct()
        Rows struct = struct()
        DormantRows cell = cell(1,0)
        RowCacheCapacity (1,1) double = 32
        CreatedRows (1,1) double = 0
        ReusedRows (1,1) double = 0
        EvictedRows (1,1) double = 0
        Group (1,1) string = "all"
        Query (1,1) string = ""
        HiddenNames string = strings(1,0)
        Enabled (1,1) logical = true
        Updating (1,1) logical = false
        Theme struct = struct('Paper',[.957,.961,.953],'Panel',[.995,.996,.990], ...
            'Ink',[.14,.20,.20],'Muted',[.39,.45,.44],'Qing',[.10,.35,.33], ...
            'QingWash',[.89,.94,.92],'Zhu',[.64,.19,.14], ...
            'BodyFont',"Arial",'CodeFont',"Monospaced")
    end
    methods
        function obj=OptionEditor(parent,options)
            arguments
                parent
                options.changedFcn = []
                options.theme (1,1) struct = struct()
            end
            assert(isempty(options.changedFcn)||isa(options.changedFcn,'function_handle'), ...
                'mdemat:experiment:OptionEditor','changedFcn must be a function handle or [].');
            obj.ChangedFcn=options.changedFcn;
            % A panel placed directly in another panel otherwise keeps its
            % native 260-by-221 pixel default instead of filling the holder.
            if ~isa(parent,'matlab.ui.container.GridLayout')
                obj.LayoutHost=uigridlayout(parent,[1,1],'Padding',0, ...
                    'RowSpacing',0,'ColumnSpacing',0,'RowHeight',{'1x'},'ColumnWidth',{'1x'});
                parent=obj.LayoutHost;
            end
            obj.Panel=uipanel(parent,'BorderType','none','Scrollable','off');
            obj.Panel.Layout.Column=1;
            obj.Grid=uigridlayout(obj.Panel,[1,1],'Padding',[0,0,0,0], ...
                'RowSpacing',0,'ColumnSpacing',0,'RowHeight',{0},'ColumnWidth',{'1x'},'Scrollable','on');
            % MATLAB ignores a container's Scrollable property when its
            % child is a grid. The content grid is the sole scroll owner.
            obj.ScrollContainer=obj.Grid;
            obj.setTheme(options.theme);
        end
        function configure(obj,definition,explicit,effective,origins,options)
            %CONFIGURE Reconcile saved source without materializing its defaults.
            arguments
                obj
                definition (1,1) struct
                explicit (1,1) struct = struct()
                effective (1,1) struct = struct()
                origins (1,1) struct = struct()
                options.preserveDraft (1,1) logical = false
                options.inherited (1,1) struct = struct()
            end
            assert(isfield(definition,'Parameters'),'mdemat:experiment:OptionEditor', ...
                'Supply a reconciled option definition.');
            declared=reshape(string({definition.Parameters.Name}),1,[]);
            assert(~ismember("smoke",declared),'mdemat:experiment:UnsupportedParameter', ...
                'Quick-validation controls are not part of the experiment editor.');
            obj.Updating=true;guard=onCleanup(@()obj.finishUpdate());
            changedDefinition=~isfield(obj.Definition,'Id')||~isfield(definition,'Id')|| ...
                string(obj.Definition.Id)~=string(definition.Id);
            sameSchema=~changedDefinition&&isequaln(obj.Definition.Parameters,definition.Parameters)&& ...
                sourceRevision(obj.Definition)==sourceRevision(definition);
            if ~changedDefinition&&~sameSchema
                % A source revision owns its current controls. Cached UI
                % from other recipes must not survive a changed contract.
                obj.clearDormantRows();
            end
            before=struct('Explicit',obj.Explicit,'Effective',obj.Effective,'Origins',obj.Origins, ...
                'RawDraft',obj.RawDraft,'Errors',obj.Errors);
            previousNames=obj.Names;
            if ~options.preserveDraft,obj.RawDraft=struct();obj.Errors=struct();end
            obj.Definition=definition;obj.Explicit=explicit;obj.Effective=effective;obj.Origins=origins;
            obj.Inherited=options.inherited;
            if isempty(fieldnames(obj.Inherited))&&isfield(definition,'SourceDefaults')
                obj.Inherited=definition.SourceDefaults;
            end
            obj.Names=declared(declared~="runtime");
            extras=reshape(string(fieldnames(explicit)),1,[]);
            extras=union(extras,reshape(string(fieldnames(obj.RawDraft)),1,[]),'stable');
            extras=reshape(extras(~ismember(extras,[obj.Names,"runtime"])),1,[]);
            obj.Names=[obj.Names,extras];
            if sameSchema&&isequal(previousNames,obj.Names)
                % A committed edit already rendered its own row. Only values
                % changed by file inheritance/normalization need another UI
                % write; unchanged controls retain focus and native scroll.
                changed=strings(1,0);
                for property=["Explicit","Effective","Origins","RawDraft","Errors"]
                    changed=union(changed,changedFields(before.(property),obj.(property)),'stable');
                end
                for name=reshape(intersect(obj.Names,changed,'stable'),1,[])
                    obj.Rows.(name)=obj.renderValue(name,obj.Rows.(name));
                end
                return;
            end
            old=reshape(string(fieldnames(obj.Rows)),1,[]);
            for name=reshape(setdiff(old,obj.Names,'stable'),1,[])
                obj.retireRow(name,obj.Rows.(name),changedDefinition);
                obj.Rows=rmfield(obj.Rows,name);
            end
            % Do not collapse an existing scrollable content grid while an
            % edit is committed: a zero content extent would reset native
            % scroll position before the same rows are restored.
            heights=obj.Grid.RowHeight;required=max(1,numel(obj.Names));
            if numel(heights)<required
                obj.Grid.RowHeight=[heights,repmat({0},1,required-numel(heights))];
            end
            for index=1:numel(obj.Names)
                name=obj.Names(index);[item,info,removed]=obj.descriptor(name);
                signature=widgetSignature(item,removed);
                if isfield(obj.Rows,name)&&obj.Rows.(name).Signature~=signature
                    obj.retireRow(name,obj.Rows.(name),changedDefinition);
                    obj.Rows=rmfield(obj.Rows,name);
                end
                if ~isfield(obj.Rows,name)
                    row=obj.takeDormantRow(name,signature);
                    if isempty(row),row=obj.createRow(name,item,info,removed,signature);end
                    obj.Rows.(name)=row;
                end
                row=obj.Rows.(name);
                if ~isequal(row.Panel.Layout.Row,index),row.Panel.Layout.Row=index;end
                if ~isequal(row.Panel.Layout.Column,1),row.Panel.Layout.Column=1;end
                row.Item=item;row.Info=info;row.Removed=removed;
                setIfChanged(row.Label,'Text',char(info.Label));setIfChanged(row.Label,'Tooltip',char(name));
                setIfChanged(row.Input,'Tooltip',char(name+newline+info.Description));
                setIfChanged(row.Help,'Tooltip',char(info.Description));
                if removed
                    obj.Errors.(name)="This option was removed from the current source. Reset it to restore a valid configuration.";
                elseif ~isfield(obj.RawDraft,name)&&isfield(obj.Errors,name)
                    obj.Errors=rmfield(obj.Errors,name);
                end
                row=obj.renderValue(name,row);obj.Rows.(name)=row;
            end
            obj.renderFilter();
            if changedDefinition,obj.scrollTo();end
        end
        function value=resourceStatistics(obj)
            %RESOURCESTATISTICS Owned UI counts, not numerical memory usage.
            value=struct('ActiveCards',numel(fieldnames(obj.Rows)), ...
                'CachedCards',numel(obj.DormantRows),'CacheCapacity',obj.RowCacheCapacity, ...
                'CreatedCards',obj.CreatedRows,'ReusedCards',obj.ReusedRows, ...
                'EvictedCards',obj.EvictedRows);
        end
        function values=parameters(obj)
            %PARAMETERS Return only genuine overrides, including explicit [].
            if ~isempty(fieldnames(obj.Errors))
                error('mdemat:experiment:ParameterRows','%s',obj.issueSummary());
            end
            values=obj.Explicit;
        end
        function values=previewValues(obj)
            %PREVIEWVALUES Read per-field values for non-executing UI context.
            % Invalid text stays in RawDraft; this record is not permission
            % to run and never replaces parameters plus full source validation.
            values=obj.Effective;
        end
        function setValue(obj,name,value)
            %SETVALUE Programmatic shortcuts use the same edit path as the UI.
            arguments
                obj
                name (1,1) string
                value
            end
            row=obj.row(name);text=encodeValue(value,row.Item);
            obj.commitText(name,text);
        end
        function setValues(obj,values)
            %SETVALUES Validate a coupled edit, then publish one atomic change.
            % Mode selectors use this to replace mutually exclusive options
            % without exposing an intermediate invalid configuration.
            arguments
                obj
                values (1,1) struct
            end
            names=reshape(string(fieldnames(values)),1,[]);
            if isempty(names),return;end
            normalized=struct();
            for name=names
                row=obj.row(name);text=encodeValue(values.(name),row.Item);
                normalized.(name)=obj.parseText(name,text);
            end
            obj.Updating=true;guard=onCleanup(@()obj.finishUpdate());
            for name=names
                obj.Explicit.(name)=normalized.(name);obj.Effective.(name)=normalized.(name);obj.Origins.(name)="explicit";
                if isfield(obj.RawDraft,name),obj.RawDraft=rmfield(obj.RawDraft,name);end
                if isfield(obj.Errors,name),obj.Errors=rmfield(obj.Errors,name);end
            end
            for name=names
                obj.Rows.(name)=obj.renderValue(name,obj.Rows.(name));
            end
            obj.SelectedName="";obj.ChangedKey="";clear guard
            obj.emit("","editValues",normalized,true,"");
        end
        function reset(obj,name)
            arguments
                obj
                name (1,1) string
            end
            obj.row(name);obj.SelectedName=name;obj.ChangedKey=name;
            for property=["Explicit","RawDraft","Errors"]
                value=obj.(property);if isfield(value,name),obj.(property)=rmfield(value,name);end
            end
            obj.restoreInherited(name);
            if obj.Rows.(name).Removed
                delete(obj.Rows.(name).Panel);obj.Rows=rmfield(obj.Rows,name);obj.Names(obj.Names==name)=[];
                obj.renderFilter();
            else
                obj.Rows.(name)=obj.renderValue(name,obj.Rows.(name));
            end
            obj.emit(name,"reset",[],true,"");
        end
        function resetGroup(obj,group)
            arguments
                obj
                group (1,1) string = obj.Group
            end
            names=obj.Names;
            if group~="all",names=names(arrayfun(@(name)obj.Rows.(name).Info.Group==group,names));end
            for name=names
                for property=["Explicit","RawDraft","Errors"]
                    value=obj.(property);if isfield(value,name),obj.(property)=rmfield(value,name);end
                end
                obj.restoreInherited(name);
                if obj.Rows.(name).Removed
                    delete(obj.Rows.(name).Panel);obj.Rows=rmfield(obj.Rows,name);obj.Names(obj.Names==name)=[];
                else
                    obj.Rows.(name)=obj.renderValue(name,obj.Rows.(name));
                end
            end
            obj.renderFilter();obj.ChangedKey="";obj.emit("","resetGroup",group,true,"");
        end
        function setFilter(obj,group,query,options)
            arguments
                obj
                group (1,1) string
                query (1,1) string = ""
                options.hidden (1,:) string = strings(1,0)
            end
            query=lower(strtrim(query));hidden=reshape(options.hidden,1,[]);
            changed=group~=obj.Group||query~=obj.Query||~isequal(hidden,obj.HiddenNames);
            if ~changed,return;end
            obj.Group=group;obj.Query=query;obj.HiddenNames=hidden;obj.renderFilter();obj.scrollTo();
        end
        function scrollTo(obj,name)
            %SCROLLTO Reveal a field through the native content-grid scroll.
            arguments
                obj
                name (1,1) string = ""
            end
            if strlength(name)==0
                scroll(obj.Grid,'top');
            else
                assert(ismember(name,obj.VisibleNames),'mdemat:experiment:HiddenParameter', ...
                    'Select the parameter category or clear its filter before scrolling to %s.',name);
                row=obj.row(name);scroll(obj.Grid,row.Panel);
            end
        end
        function value=controls(obj,name)
            arguments
                obj
                name (1,1) string
            end
            value=obj.row(name);
        end
        function setEnabled(obj,enabled)
            arguments
                obj
                enabled (1,1) logical
            end
            if obj.Enabled==enabled,return;end
            obj.Enabled=enabled;
            for name=obj.Names
                row=obj.Rows.(name);
                setIfChanged(row.Input,'Enable',onOff(enabled&&~row.Removed&&row.Item.Kind~="empty"));
                setIfChanged(row.Reset,'Enable',onOff(enabled&&(isfield(obj.Explicit,name)||isfield(obj.RawDraft,name)||row.Removed)));
            end
        end
        function setTheme(obj,theme)
            %SETTHEME Style only owned controls, once when the theme changes.
            arguments
                obj
                theme (1,1) struct
            end
            next=obj.Theme;
            for name=reshape(string(fieldnames(next)),1,[])
                if isfield(theme,name),next.(name)=theme.(name);end
            end
            changed=~isequaln(next,obj.Theme);obj.Theme=next;
            obj.Panel.BackgroundColor=next.Paper;obj.Grid.BackgroundColor=next.Paper;
            if ~isempty(obj.LayoutHost)&&isgraphics(obj.LayoutHost),obj.LayoutHost.BackgroundColor=next.Paper;end
            if ~changed,return;end
            for name=obj.Names
                row=obj.styleRow(obj.Rows.(name));obj.Rows.(name)=obj.renderValue(name,row);
            end
            for index=1:numel(obj.DormantRows)
                cached=obj.DormantRows{index};cached.Row=obj.styleRow(cached.Row);obj.DormantRows{index}=cached;
            end
        end
        function yes=hasInvalidDraft(obj)
            yes=~isempty(fieldnames(obj.Errors));
        end
        function text=issueSummary(obj)
            names=reshape(string(fieldnames(obj.Errors)),1,[]);lines=strings(size(names));
            for index=1:numel(names),lines(index)=names(index)+": "+obj.Errors.(names(index));end
            text=join(lines,newline);
        end
        function value=snapshot(obj)
            %SNAPSHOT Plain edit data only; no UI handles or numerical objects.
            value=struct('Explicit',obj.Explicit,'RawDraft',obj.RawDraft,'Errors',obj.Errors);
        end
        function restoreDraft(obj,value)
            arguments
                obj
                value (1,1) struct
            end
            assert(all(isfield(value,{'Explicit','RawDraft','Errors'}))&& ...
                mdemat.utils.base.isPlainValue(value),'mdemat:experiment:OptionEditor','Invalid draft snapshot.');
            changed=union(changedFields(obj.RawDraft,value.RawDraft),changedFields(obj.Errors,value.Errors),'stable');
            obj.RawDraft=value.RawDraft;obj.Errors=value.Errors;
            obj.configure(obj.Definition,value.Explicit,obj.Effective,obj.Origins, ...
                inherited=obj.Inherited,preserveDraft=true);
            % These fields were installed before configure took its own
            % comparison snapshot. Restore their actual text/error controls
            % explicitly, while keeping all unrelated rows untouched.
            for name=reshape(intersect(obj.Names,changed,'stable'),1,[])
                obj.Rows.(name)=obj.renderValue(name,obj.Rows.(name));
            end
        end
        function delete(obj)
            % Break the callback's reference to its owning window, including
            % when a caller retains an invalid editor handle after closing.
            obj.ChangedFcn=[];
            if ~isempty(obj.LayoutHost)&&isgraphics(obj.LayoutHost)
                delete(obj.LayoutHost);
            elseif ~isempty(obj.Panel)&&isgraphics(obj.Panel)
                delete(obj.Panel);
            end
            obj.Rows=struct();obj.DormantRows=cell(1,0);obj.RawDraft=struct();obj.Errors=struct();
        end
    end
    methods (Static)
        function widths=columnWidths()
            %COLUMNWIDTHS Shared label, value and provenance/reset columns.
            widths={175,'1x',120};
        end
    end
    methods (Access=private)
        function retireRow(obj,name,row,retain)
            if ~retain||row.Removed
                delete(row.Panel);return;
            end
            % Keep only widgets while another real recipe is selected. A
            % hidden card occupies an existing grid cell, never a trailing
            % row that could enlarge the native scrollable content extent.
            setIfChanged(row.Panel,'Visible','off');
            setIfChanged(row.Input,'Enable','off');setIfChanged(row.Reset,'Enable','off');
            if ~isequal(row.Panel.Layout.Row,1),row.Panel.Layout.Row=1;end
            if ~isequal(row.Panel.Layout.Column,1),row.Panel.Layout.Column=1;end
            row.Item=struct();row.Info=struct();row.ChoiceValues={};row.ChoiceIds={};
            obj.DormantRows{end+1}=struct('Name',name,'Row',row);
            if numel(obj.DormantRows)>obj.RowCacheCapacity
                oldest=obj.DormantRows{1};delete(oldest.Row.Panel);
                obj.DormantRows(1)=[];obj.EvictedRows=obj.EvictedRows+1;
            end
        end
        function row=takeDormantRow(obj,name,signature)
            row=[];
            for index=1:numel(obj.DormantRows)
                cached=obj.DormantRows{index};
                if cached.Name==name&&cached.Row.Signature==signature
                    row=cached.Row;obj.DormantRows(index)=[];
                    obj.ReusedRows=obj.ReusedRows+1;return;
                end
            end
        end
        function clearDormantRows(obj)
            for index=1:numel(obj.DormantRows)
                cached=obj.DormantRows{index};delete(cached.Row.Panel);
            end
            obj.DormantRows=cell(1,0);
        end
        function row=createRow(obj,name,item,info,removed,signature)
            panel=uipanel(obj.Grid,'BorderType','none');
            panel.Layout.Column=1;
            layout=uigridlayout(panel,[2,3],'ColumnWidth',obj.columnWidths(), ...
                'RowHeight',{34,'1x'},'Padding',[4,8,4,10],'RowSpacing',6,'ColumnSpacing',12);
            label=uilabel(layout,'Text',char(info.Label),'WordWrap','on','FontWeight','bold');
            label.Layout.Row=1;label.Layout.Column=1;
            kind=widgetKind(item,removed);
            switch kind
                case "dropdown"
                    input=uidropdown(layout,'Items',{'Loading'},'ValueChangedFcn',@(~,~)obj.inputEdited(name));
                case "multiselect"
                    input=uilistbox(layout,'Items',{'Loading'},'Multiselect','on','ValueChangedFcn',@(~,~)obj.inputEdited(name));
                case "logical"
                    input=uicheckbox(layout,'Text','','ValueChangedFcn',@(~,~)obj.inputEdited(name));
                case "number"
                    input=uieditfield(layout,'numeric','HorizontalAlignment','left','ValueChangedFcn',@(~,~)obj.inputEdited(name));
                case "json"
                    input=uitextarea(layout,'WordWrap','off','ValueChangedFcn',@(~,~)obj.inputEdited(name));
                otherwise
                    input=uieditfield(layout,'text','ValueChangedFcn',@(~,~)obj.inputEdited(name));
            end
            input.Layout.Row=1;input.Layout.Column=2;input.Tooltip=char(name+newline+info.Description);
            provenance=uigridlayout(layout,[1,2],'ColumnWidth',{'1x',48},'Padding',[0,0,0,0],'ColumnSpacing',5);
            provenance.Layout.Row=1;provenance.Layout.Column=3;
            source=uilabel(provenance,'Text','Default','FontSize',11,'WordWrap','on');
            reset=uibutton(provenance,'Text','Reset','Tooltip','Restore the inherited file/default value.', ...
                'ButtonPushedFcn',@(~,~)obj.reset(name));
            help=uilabel(layout,'Text',char(info.Description),'WordWrap','on','FontSize',11,'FontColor',[.35,.35,.35]);
            help.Layout.Row=2;help.Layout.Column=[1,3];
            row=struct('Panel',panel,'Layout',layout,'MetaLayout',provenance, ...
                'Input',input,'Reset',reset,'Source',source,'Label',label,'Help',help, ...
                'Kind',kind,'Signature',signature,'Item',item,'Info',info,'Removed',removed, ...
                'ChoiceValues',{{}},'ChoiceIds',{{}},'Height',100);
            if ismember(kind,["multiselect","json"])
                layout.RowHeight={110,'1x'};row.Height=176;
            end
            row=obj.styleRow(row);
            obj.CreatedRows=obj.CreatedRows+1;
        end
        function row=renderValue(obj,name,row)
            value=row.Item.Default;
            if isfield(obj.Effective,name),value=obj.Effective.(name);end
            if isfield(obj.Explicit,name),value=obj.Explicit.(name);end
            if isfield(obj.RawDraft,name)
                if row.Kind=="text",setIfChanged(row.Input,'Value',char(obj.RawDraft.(name)));
                elseif row.Kind=="json",setIfChanged(row.Input,'Value',cellstr(splitlines(obj.RawDraft.(name))));end
            elseif ismember(row.Kind,["dropdown","multiselect"])
                row=renderChoices(row,value);
            elseif row.Kind=="logical"&&islogical(value)&&isscalar(value)
                setIfChanged(row.Input,'Value',value);
            elseif row.Kind=="number"&&isnumeric(value)&&isscalar(value)&&isreal(value)&&isfinite(value)
                setIfChanged(row.Input,'Value',double(value));
            else
                if row.Kind=="text",setIfChanged(row.Input,'Value',char(encodeValue(value,row.Item)));
                elseif row.Kind=="json",setIfChanged(row.Input,'Value',cellstr(splitlines(mdemat.application.experiment.formatOptionsJSON(value,prettyPrint=true))));end
            end
            origin="default";if isfield(obj.Origins,name),origin=string(obj.Origins.(name));end
            if isfield(obj.Explicit,name)||isfield(obj.RawDraft,name),origin="explicit";end
            switch origin
                case "explicit",caption="Edited";
                case "file",caption="Options file";
                otherwise,caption="Default";
            end
            setIfChanged(row.Source,'Text',char(caption));
            setIfChanged(row.Source,'Tooltip',char("Parameter "+name+" | source: "+origin));
            setIfChanged(row.Input,'Enable',onOff(obj.Enabled&&~row.Removed&&row.Item.Kind~="empty"));
            setIfChanged(row.Reset,'Enable',onOff(obj.Enabled&&(isfield(obj.Explicit,name)||isfield(obj.RawDraft,name)||row.Removed)));
            color=obj.Theme.Muted;help=row.Info.Description;
            if isfield(obj.Errors,name),color=obj.Theme.Zhu;help=obj.Errors.(name);end
            setIfChanged(row.Help,'FontColor',color);setIfChanged(row.Help,'Text',char(help));
        end
        function row=styleRow(obj,row)
            theme=obj.Theme;row.Panel.BackgroundColor=theme.Paper;
            row.Layout.BackgroundColor=theme.Paper;row.MetaLayout.BackgroundColor=theme.Paper;
            for control={row.Input,row.Label,row.Source,row.Help,row.Reset}
                component=control{1};
                component.FontName=theme.BodyFont;component.FontSize=13;component.FontColor=theme.Ink;
            end
            row.Source.FontSize=11;row.Source.FontColor=theme.Muted;
            row.Help.FontSize=11;row.Help.FontColor=theme.Muted;
            if isprop(row.Input,'BackgroundColor'),row.Input.BackgroundColor=theme.Panel;end
            if ismember(row.Kind,["json","text"]),row.Input.FontName=theme.CodeFont;end
            row.Reset.BackgroundColor=theme.QingWash;row.Reset.FontColor=theme.Qing;row.Reset.FontSize=11;
        end
        function inputEdited(obj,name)
            if obj.Updating||~obj.Enabled,return;end
            row=obj.row(name);
            if ismember(row.Kind,["dropdown","multiselect"])
                ids=string(row.Input.Value);positions=find(ismember(string(row.ChoiceIds),ids));
                if row.Kind=="dropdown"
                    value=row.ChoiceValues{positions};
                elseif row.Item.Kind=="string"
                    value=reshape(string([row.ChoiceValues{positions}]),1,[]);
                else
                    value=reshape([row.ChoiceValues{positions}],1,[]);
                end
                text=encodeValue(value,row.Item);
            elseif ismember(row.Kind,["number","logical"])
                text=encodeValue(row.Input.Value,row.Item);
            elseif row.Kind=="json"
                text=join(string(row.Input.Value),newline);
            else
                text=string(row.Input.Value);
            end
            obj.commitText(name,text);
        end
        function commitText(obj,name,text)
            row=obj.row(name);obj.SelectedName=name;obj.ChangedKey=name;
            try
                value=obj.parseText(name,text);
            catch failure
                obj.RawDraft.(name)=text;obj.Errors.(name)=string(failure.message);
                obj.Rows.(name)=obj.renderValue(name,row);obj.emit(name,"edit",[],false,string(failure.message));return;
            end
            obj.Explicit.(name)=value;obj.Effective.(name)=value;obj.Origins.(name)="explicit";
            if isfield(obj.RawDraft,name),obj.RawDraft=rmfield(obj.RawDraft,name);end
            if isfield(obj.Errors,name),obj.Errors=rmfield(obj.Errors,name);end
            obj.Rows.(name)=obj.renderValue(name,row);obj.emit(name,"edit",value,true,"");
        end
        function value=parseText(obj,name,text)
            row=obj.row(name);
            supplied=mdemat.application.experiment.parseParameterRows(obj.Definition,{char(name),char(text),'explicit'});
            if isfield(obj.Definition,'Source')&&isfield(obj.Definition.Source,'Parameters')
                native=obj.Definition.Source.Parameters;
                selected=native(string({native.Name})==name);
                supplied=mdemat.application.experiment.validateOptions(supplied,selected);
            else
                supplied=mdemat.application.experiment.validateOptions(supplied,obj.Definition.Parameters);
            end
            value=supplied.(name);
            if row.Item.Kind=="double"
                assert(isnumeric(value)&&isreal(value)&&~any(isnan(value),'all'), ...
                    'mdemat:experiment:ParameterRows','Use real numerical data.');
                if isfield(row.Item,'FiniteOnly')&&row.Item.FiniteOnly
                    assert(all(isfinite(value),'all'),'mdemat:experiment:ParameterRows','Use finite numerical data.');
                end
                if row.Item.Shape=="scalar",assert(isscalar(value)||row.Item.AllowEmpty&&isempty(value), ...
                        'mdemat:experiment:ParameterRows','This option requires one number or a permitted [].');end
            end
        end
        function restoreInherited(obj,name)
            if isfield(obj.Inherited,name),obj.Effective.(name)=obj.Inherited.(name);
            elseif isfield(obj.Effective,name),obj.Effective=rmfield(obj.Effective,name);end
            % A file-owned inherited value retains its origin. If explicit
            % hid it, the controller supplies the reviewed origin on configure.
            obj.Origins.(name)="default";
        end
        function renderFilter(obj)
            heights=repmat({0},1,max(1,numel(obj.Names)));visible=strings(1,0);
            for index=1:numel(obj.Names)
                name=obj.Names(index);row=obj.Rows.(name);
                if ~isequal(row.Panel.Layout.Row,index),row.Panel.Layout.Row=index;end
                if ~isequal(row.Panel.Layout.Column,1),row.Panel.Layout.Column=1;end
                show=(obj.Group=="all"||string(row.Info.Group)==obj.Group)&&~ismember(name,obj.HiddenNames);
                if strlength(obj.Query)>0,show=show&&contains(lower(name+" "+row.Info.Label+" "+row.Info.Description),obj.Query);end
                if string(row.Panel.Visible)~=onOff(show),row.Panel.Visible=onOff(show);end
                if show,heights{index}=row.Height;visible(end+1)=name;end %#ok<AGROW> Bounded by declared options.
            end
            % Reassigning an unchanged native layout can reset its scroll.
            % Only real source/filter geometry changes need a layout update.
            if ~isequal(obj.Grid.RowHeight,heights),obj.Grid.RowHeight=heights;end
            obj.VisibleNames=visible;
        end
        function [item,info,removed]=descriptor(obj,name)
            position=find(string({obj.Definition.Parameters.Name})==name,1);removed=isempty(position);
            if removed
                item=struct('Name',name,'Kind',"string",'Shape',"scalar",'AllowEmpty',true,'Choices',[],'Default',"");
                info=mdemat.application.experiment.parameterInfo(struct(),name);info.Group="advanced";
                info.Label=name;info.Section="Source conflicts";info.Description="This option no longer exists in the saved source. Reset it to remove the obsolete override.";
            else
                item=obj.Definition.Parameters(position);info=mdemat.application.experiment.parameterInfo(obj.Definition,name);
                item.FiniteOnly=true;
                if isfield(obj.Definition,'Source')&&isfield(obj.Definition.Source,'Parameters')
                    native=obj.Definition.Source.Parameters;
                    match=find(string({native.Name})==name,1);
                    if ~isempty(match)&&isfield(native,'Validators')
                        item.FiniteOnly=contains(string(native(match).Validators),'mustBeFinite');
                    end
                end
                if item.Kind=="double"&&isfield(item,'NativeType')&&item.NativeType==""
                    item.FiniteOnly=true; % GUI scalar alternatives to native callback arguments.
                end
                if ~isfield(obj.Inherited,name),obj.Inherited.(name)=item.Default;end
            end
        end
        function value=row(obj,name)
            assert(isfield(obj.Rows,name),'mdemat:experiment:UnknownParameter','Unknown editable option %s.',name);
            value=obj.Rows.(name);
        end
        function emit(obj,name,action,value,valid,message)
            if obj.Updating||isempty(obj.ChangedFcn),return;end
            change=struct('Name',name,'Action',action,'Value',[],'Valid',valid,'Message',message);
            change.Value=value; % Cell matrices must remain inside one event record.
            obj.ChangedFcn(obj,change);
        end
        function finishUpdate(obj)
            if isvalid(obj),obj.Updating=false;end
        end
    end
end

function kind=widgetKind(item,removed)
kind="text";
if removed
    return;
end
if ismember(item.Kind,["struct","cell"])
    kind="json";
elseif ~isempty(item.Choices)&&ismember(item.Kind,["double","string"])
    if item.Shape=="scalar"
        kind="dropdown";
    elseif item.Shape=="row"
        kind="multiselect";
    end
elseif item.Kind=="logical"&&item.Shape=="scalar"
    kind="logical";
elseif item.Kind=="double"&&item.Shape=="scalar"&&~item.AllowEmpty&& ...
        (~isfield(item,'FiniteOnly')||item.FiniteOnly)&& ...
        isnumeric(item.Default)&&isscalar(item.Default)&&isreal(item.Default)&&isfinite(item.Default)
    kind="number";
end
end
function signature=widgetSignature(item,removed)
signature=string(jsonencode(struct('Kind',widgetKind(item,removed),'Choices',item.Choices, ...
    'AllowEmpty',item.AllowEmpty,'Shape',item.Shape)));
end
function text=encodeValue(value,item)
if item.Kind=="string"&&item.Shape=="scalar"&&(ischar(value)||isstring(value)&&isscalar(value))
    text=string(value);
else,text=mdemat.application.experiment.formatOptionsJSON(value);end
end
function row=renderChoices(row,value)
choices=reshape(row.Item.Choices,1,[]);values=num2cell(choices);labels=string(choices);
if row.Item.Kind=="string",values=arrayfun(@(v){string(v)},choices);end
nullableNumeric=row.Item.Kind=="double";
nullableNative=row.Item.Kind=="string"&&isfield(row.Item,'NativeType')&&row.Item.NativeType==""&&row.Item.AllowEmpty;
if row.Kind=="dropdown"&&row.Item.AllowEmpty&&(nullableNumeric||nullableNative)
    values=[{[]},values];labels=["Automatic ([]) ",labels];
end
selected=zeros(1,0);
if row.Kind=="dropdown"
    for k=1:numel(values),if isequaln(values{k},value),selected=k;break;end;end
    if isempty(selected)
        values{end+1}=value;labels(end+1)="Current: "+encodeValue(value,row.Item);selected=numel(values);
    end
elseif ~isempty(value)
    for k=1:numel(values),if any(ismember(value,values{k}),'all'),selected(end+1)=k;end;end %#ok<AGROW>
end
ids=cellstr("choice"+string(1:numel(values)));labels(strlength(labels)==0)="Empty text";
setIfChanged(row.Input,'Items',cellstr(labels));setIfChanged(row.Input,'ItemsData',ids);
if row.Kind=="dropdown",setIfChanged(row.Input,'Value',ids{selected});else,setIfChanged(row.Input,'Value',ids(selected));end
row.ChoiceValues=values;row.ChoiceIds=ids;
end
function value=onOff(flag)
value='off';if flag,value='on';end
end

function names=changedFields(before,after)
names=union(reshape(string(fieldnames(before)),1,[]),reshape(string(fieldnames(after)),1,[]),'stable');
keep=false(size(names));
for index=1:numel(names)
    name=names(index);keep(index)=~isfield(before,name)||~isfield(after,name)||~isequaln(before.(name),after.(name));
end
names=reshape(names(keep),1,[]);
end
function value=sourceRevision(definition)
value="";if isfield(definition,'SourceStamp'),value=string(definition.SourceStamp);end
if isfield(definition,'Source')
    if isfield(definition.Source,'SchemaSHA256')
        value=value+"|"+string(definition.Source.SchemaSHA256);
    elseif isfield(definition.Source,'Parameters')
        % Small owned fixtures may not carry a precomputed native digest.
        value=value+"|"+string(jsonencode(definition.Source.Parameters));
    end
end
end
function setIfChanged(component,property,value)
current=component.(property);
if (ischar(value)||isstring(value))&& ...
        (ischar(current)||isstring(current)||isa(current,'matlab.lang.OnOffSwitchState'))
    same=isequaln(string(current),string(value));
else
    same=isequaln(current,value);
end
if ~same,component.(property)=value;end
end
