function internal=exampleOptions(options)
%EXAMPLEOPTIONS Bind public example controls to existing study protocols.
%   Public examples use lowerCamelCase, including research.config/study.
%   Config keys retain their model meaning; study keys name the owner's
%   declared study parameters. This local bridge does not alter either.
arguments
    options (1,1) struct
end
internal=struct('Smoke',false,'Plot',false,'MakePlots',false, ...
    'Verbose',false,'Write',false,'OutputDirectory',"", ...
    'Overwrite',false,'Research',struct());
mapping={'smoke','Smoke';'plot','Plot';'verbose','Verbose'; ...
    'outputDirectory','OutputDirectory';'overwrite','Overwrite'; ...
    'meshType','MeshType';'meshSeed','MeshSeed'};
for k=1:size(mapping,1)
    if isfield(options,mapping{k,1})
        internal.(mapping{k,2})=options.(mapping{k,1});
    end
end
internal.MakePlots=internal.Plot;
internal.Write=strlength(string(internal.OutputDirectory))>0;
if isfield(options,'outputFile')
    internal.Write=internal.Write || strlength(string(options.outputFile))>0;
end
if isfield(options,'research')
    research=options.research;
    assert(isstruct(research) && isscalar(research) && ...
        all(ismember(fieldnames(research),{'config','study'})), ...
        'mdemat:execution:ResearchOptions', ...
        'research accepts only scalar config and study patches.');
    for name=fieldnames(research).'
        patch=research.(name{1});
        assert(isstruct(patch) && isscalar(patch), ...
            'mdemat:execution:ResearchOptions','Research patches must be scalar structs.');
        if strcmp(name{1},'study')
            converted=struct();
            for key=fieldnames(patch).'
                text=key{1};
                assert(isstrprop(text(1),'lower'), 'mdemat:execution:ResearchOptions', ...
                    'Public study keys must use lowerCamelCase.');
                converted.([upper(text(1)),text(2:end)])=patch.(text);
            end
            patch=converted;
        end
        internal.Research.([upper(name{1}(1)),name{1}(2:end)])=patch;
    end
end
if internal.Smoke
    internal.Plot=false;
    internal.MakePlots=false;
    internal.Verbose=false;
    internal.Write=false;
    internal.OutputDirectory="";
end
end
