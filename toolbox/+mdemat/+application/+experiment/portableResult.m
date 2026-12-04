function record=portableResult(result)
%PORTABLERESULT Export accepted values through explicit trusted data protocols.
%   Numeric class, shape, sparsity and complex values remain untouched. Use
%   utils.io.writeRecord/readRecord for exact MAT/JSON storage. This is a
%   result for inspection, not an integrator checkpoint or a resume promise.
%   Unknown resources and executable callbacks are never inspected or run.
required={'Version','Problem','Experiment','MeshType','State','Solution','Tables', ...
    'Report','Manifest','Visualization','Details'};
assert(isstruct(result)&&isscalar(result)&&all(isfield(result,required)), ...
    'mdemat:experiment:PortableResult','Supply one standard example result.');
omissions=struct('Path',{},'Type',{},'Reason',{});
value=convert(result,"$.Result");
record=struct('Schema','MdeMat.portableExampleResult','Version','1.0.0', ...
    'Result',value,'Omissions',omissions,'ResumeSupported',false, ...
    'Purpose','Accepted numeric results for inspection; callbacks, live resources and method continuation are not reconstructed.');

    function output=convert(input,location)
        type=class(input);
        if ismember(type,{'double','single','int8','uint8','int16','uint16','int32','uint32', ...
                'int64','uint64','logical','char','string'})
            output=input;
        elseif strcmp(type,'struct')
            output=input;
            for index=1:numel(input)
                suffix="";if numel(input)>1,suffix="("+index+")";end
                for key=fieldnames(input).'
                    name=key{1};output(index).(name)=convert(input(index).(name),location+suffix+"."+name);
                end
            end
        elseif strcmp(type,'cell')
            output=input;
            for index=1:numel(input),output{index}=convert(input{index},location+"{"+index+"}");end
        elseif strcmp(type,'table')
            names=input.Properties.VariableNames;columns=cell(1,numel(names));
            for index=1:numel(names)
                name=names{index};data=convert(input.(name),location+".("+name+")");
                columns{index}=struct('Name',name,'Data',{data});
            end
            metadata=struct('VariableNames',{names},'RowNames',{input.Properties.RowNames}, ...
                'Description',input.Properties.Description,'DimensionNames',{input.Properties.DimensionNames}, ...
                'VariableDescriptions',{input.Properties.VariableDescriptions}, ...
                'VariableUnits',{input.Properties.VariableUnits}, ...
                'UserData',{convert(input.Properties.UserData,location+".Properties.UserData")});
            output=struct('Schema','MdeMat.tableValues','Class','table','Size',size(input), ...
                'Columns',{columns},'Properties',metadata, ...
                'Scope','Column values and the listed standard properties; original typed tables can also be exported with writeTables.');
        elseif ismember(type,{'mdemat.custom.execution.State','mdemat.custom.execution.SpatialState','mdemat.custom.execution.KineticState', ...
                'mdemat.application.plasma.HermiteState','mdemat.application.plasma.ApHermiteState', ...
                'mdemat.application.radiation.MacroMicroState'})&&isscalar(input)
            try
                snapshot=input.snapshot(omitCallbacks=true);
                for index=1:numel(snapshot.callbackNames)
                    note(location+".Coefs."+snapshot.callbackNames{index},'function_handle', ...
                        'The explicit state snapshot omits executable coefficients; numerical fields are retained.');
                end
                output=struct('Schema','MdeMat.stateSnapshot','Class',type, ...
                    'Record',convert(snapshot,location+".Record"));
            catch failure
                output=omit(location,type,"The known state snapshot could not represent this value: "+string(failure.identifier)+" "+string(failure.message));
            end
        elseif ismember(type,{'mdemat.data.mesh.Grid','mdemat.data.mesh.Triangulation', ...
                'mdemat.data.mesh.Graph','mdemat.data.mesh.SeparableGraph'})&&isscalar(input)
            try
                description=mdemat.data.mesh.describeRepresentation(input);
                output=struct('Schema','MdeMat.representation','Class',type, ...
                    'Record',convert(description,location+".Record"));
            catch failure
                output=omit(location,type,"The known mesh descriptor failed: "+string(failure.identifier)+" "+string(failure.message));
            end
        elseif strcmp(type,'mdemat.common.fem.Space')&&isscalar(input)
            try
                description=mdemat.common.fem.describeSpace(input);
                output=struct('Schema','MdeMat.representation','Class',type, ...
                    'Record',convert(description,location+".Record"));
            catch failure
                output=omit(location,type,"The known finite-element descriptor failed: "+string(failure.identifier)+" "+string(failure.message));
            end
        else
            reason="No explicit portable-result protocol is registered for this type; the value was not inspected.";
            if strcmp(type,'function_handle'),reason="Executable callbacks are not exported or invoked.";
            elseif startsWith(type,'matlab.ui.')||startsWith(type,'matlab.graphics.')
                reason="A live graphics resource has no portable numeric value.";
            end
            output=omit(location,type,reason);
        end
    end
    function output=omit(location,type,reason)
        note(location,type,reason);
        output=struct('Schema','MdeMat.omittedValue','Type',type,'Path',char(location),'Reason',char(reason));
    end
    function note(location,type,reason)
        omissions(end+1)=struct('Path',char(location),'Type',type,'Reason',char(reason));
    end
end
