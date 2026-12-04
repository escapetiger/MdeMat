function result=restorePortableResult(record)
%RESTOREPORTABLERESULT Reconstruct known accepted values for inspection only.
% Only fixed mathematical data codecs are used; saved class names never
% select arbitrary constructors. Callback slots receive an explicit error
% function, not saved executable code. This cannot resume a numerical solve.
assert(isstruct(record)&&isscalar(record)&&all(isfield(record,{'Schema','Version','Result','Omissions','ResumeSupported'}))&& ...
    string(record.Schema)=="MdeMat.portableExampleResult"&&string(record.Version)=="1.0.0"&& ...
    isequal(record.ResumeSupported,false)&&mdemat.utils.base.isPlainValue(record), ...
    'mdemat:experiment:PortableResult','Supply a plain portable example result record.');
result=restore(record.Result);
assert(isstruct(result)&&isscalar(result)&&isfield(result,'Details'), ...
    'mdemat:experiment:PortableResult','The portable result envelope is incomplete.');
result.Visualization=struct();
result.Details.WorkerTransport=struct('InspectionOnly',true,'ResumeSupported',false, ...
    'Omissions',{record.Omissions},'Scope','Accepted numeric values and allowlisted mathematical representations; callbacks and live graphics are not transferred.');

    function output=restore(input)
        output=input;
        if iscell(input)
            for index=1:numel(input),output{index}=restore(input{index});end
        elseif isstruct(input)
            if isscalar(input)&&isfield(input,'Schema')&&ischar(input.Schema)
                switch input.Schema
                    case 'MdeMat.tableValues'
                        assert(all(isfield(input,{'Columns','Properties','Size'})),'mdemat:experiment:PortableTable','Missing portable table fields.');
                        columns=input.Columns;values=cell(1,numel(columns));
                        for column=1:numel(columns),values{column}=restore(columns{column}.Data);end
                        p=input.Properties;output=table(values{:},'VariableNames',p.VariableNames);
                        assert(isequal(size(output),input.Size),'mdemat:experiment:PortableTable','Reconstructed table shape differs.');
                        for key={'RowNames','Description','DimensionNames','VariableDescriptions','VariableUnits','UserData'}
                            output.Properties.(key{1})=restore(p.(key{1}));
                        end
                        return;
                    case 'MdeMat.representation'
                        description=restore(input.Record);
                        switch input.Class
                            case {'mdemat.data.mesh.Grid','mdemat.data.mesh.Triangulation','mdemat.data.mesh.Graph','mdemat.data.mesh.SeparableGraph'}
                                output=mdemat.data.mesh.restoreRepresentation(description);
                            case 'mdemat.common.fem.Space'
                                output=mdemat.common.fem.restoreSpace(description);
                            otherwise
                                error('mdemat:experiment:PortableRepresentation','Unsupported mathematical representation class.');
                        end
                        assert(strcmp(class(output),input.Class),'mdemat:experiment:PortableRepresentation','Representation class differs after inspection import.');
                        return;
                    case 'MdeMat.stateSnapshot'
                        description=restore(input.Record);callbacks=struct();
                        for callback=reshape(description.callbackNames,1,[]),callbacks.(callback{1})=@unavailableCallback;end
                        switch input.Class
                            case {'mdemat.custom.execution.State','mdemat.custom.State'}
                                output=mdemat.custom.execution.State.fromRecord(description,callbacks=callbacks);
                            case {'mdemat.custom.execution.SpatialState','mdemat.custom.SpatialState'}
                                output=mdemat.custom.execution.SpatialState.fromRecord(description,callbacks=callbacks);
                            case {'mdemat.custom.execution.KineticState','mdemat.custom.KineticState'}
                                output=mdemat.custom.execution.KineticState.fromRecord(description,callbacks=callbacks);
                            case 'mdemat.application.plasma.HermiteState',output=mdemat.application.plasma.HermiteState.fromRecord(description,callbacks=callbacks);
                            case 'mdemat.application.plasma.ApHermiteState',output=mdemat.application.plasma.ApHermiteState.fromRecord(description,callbacks=callbacks);
                            case 'mdemat.application.radiation.MacroMicroState',output=mdemat.application.radiation.MacroMicroState.fromRecord(description,callbacks=callbacks);
                            otherwise,error('mdemat:experiment:PortableState','Unsupported accepted-state class.');
                        end
                        return;
                    case 'MdeMat.omittedValue'
                        % Omission metadata remain visible in reports. They
                        % are never guessed into arrays or executable code.
                        return;
                end
            end
            for index=1:numel(input)
                for key=fieldnames(input).',output(index).(key{1})=restore(input(index).(key{1}));end
            end
        end
    end
end

function varargout=unavailableCallback(varargin) %#ok<STOUT,INUSD>
error('mdemat:experiment:InspectionOnly','An inspection result has no executable coefficient callbacks; configure a new experiment to solve again.');
end
