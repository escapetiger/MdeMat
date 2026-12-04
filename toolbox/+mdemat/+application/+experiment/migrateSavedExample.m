function [id,parameters,notice]=migrateSavedExample(id,parameters,legacySession)
%MIGRATESAVEDEXAMPLE Import unambiguous saved problem/workflow identities.
% This is a one-way GUI-session importer, not a second CLI or preset API.
% Removed configurable examples become fixed mathematical problem entries.
% Their old effective defaults are retained where the named entry differs.
% Only a session explicitly identified as legacy translates empty inheritance
% sentinels; the default preserves the strict flat options contract.
arguments
    id (1,1) string
    parameters (1,1) struct
    legacySession (1,1) logical = false
end
assert(mdemat.utils.base.isPlainValue(parameters), ...
    'mdemat:experiment:SavedExample','Saved experiment options must be plain data.');
oldId=id;changes=strings(1,0);
switch id
    case "generalEllipticExample"
        id="anisotropicEllipticExample";
    case "generalDiffusionExample"
        id="affineDiffusionExample";
    case "conservationStudy"
        id="manufacturedBurgersStudy";
    case "timeDependentDiffusionStudy"
        id="boundaryDrivenDiffusionStudy";
    case "conservationLawExample"
        requireNoLegacyFile(parameters);
        equation="burgers";
        if isfield(parameters,'equation')
            equation=string(parameters.equation);
            assert(isscalar(equation)&&ismember(equation,["burgers","linear-system"]), ...
                'mdemat:experiment:SavedExample','The saved conservation-law model must be burgers or linear-system.');
            parameters=rmfield(parameters,'equation');
        end
        if equation=="burgers"
            id="burgersExample";
            % The removed configurator used .03; the independently named
            % Burgers example has always used .05. Preserve the old solve.
            if ~isfield(parameters,'finalTime'),parameters.finalTime=.03;end
        else
            id="coupledConservationExample";
            if isfield(parameters,'shock')
                assert(isequal(parameters.shock,false),'mdemat:example:ConservationShock', ...
                    'The saved linear-system model cannot select a Burgers shock.');
                parameters=rmfield(parameters,'shock');
            end
            if ~isfield(parameters,'dimension'),parameters.dimension=1;end
            if ~isfield(parameters,'resolution'),parameters.resolution=8;end
        end
    case "doublyConservativeDiffusionExample"
        requireNoLegacyFile(parameters);
        model="smooth";
        if isfield(parameters,'caseName')
            model=string(parameters.caseName);
            assert(isscalar(model)&&ismember(model,["smooth","porous-medium"]), ...
                'mdemat:experiment:SavedExample','The saved diffusion model must be smooth or porous-medium.');
            parameters=rmfield(parameters,'caseName');
        end
        if model=="smooth",id="heatConservationStudy";else,id="porousMediumExample";end
end
[id,parameters]=migrateBoundaryStudy(id,parameters,legacySession);
if id~=oldId,changes(end+1)=oldId+" -> "+id;end
stationary=["poissonExample","poissonStudy", ...
    "anisotropicEllipticExample","ellipticStudy","reactionDiffusionExample"];
if ismember(id,stationary)&&isfield(parameters,'plotTimes')
    assert(isempty(parameters.plotTimes),'mdemat:experiment:SavedExampleReview', ...
        'A stationary elliptic problem has no observation times. Remove the saved plotTimes before importing.');
    parameters=rmfield(parameters,'plotTimes');changes(end+1)="removed unused stationary plotTimes";
end
if id=="ellipticStudy"
    if isfield(parameters,'experiment')&&ismember(string(parameters.experiment),["time","joint"])
        error('mdemat:example:StationaryTime','A stationary elliptic equation has no temporal refinement.');
    end
    unused=intersect(["finalTime","dt","timeMethod","couplingExponent","controlFraction"], ...
        string(fieldnames(parameters)),'stable');
    if ~isempty(unused)
        parameters=rmfield(parameters,cellstr(unused));
        changes(end+1)="removed unused stationary controls: "+join(unused,", ");
    end
end
notice="";if ~isempty(changes),notice=join(changes,"; ");end
end

function requireNoLegacyFile(parameters)
% Backfilling an old default as explicit must never override a personal file.
% Such files can also contain the removed model selector; require deliberate
% conversion to a fixed-problem preset instead of guessing its provenance.
if isfield(parameters,'configFile')&&strlength(string(parameters.configFile))>0
    error('mdemat:experiment:SavedExampleReview', ...
        ['This saved configurable example uses a personal options file. ' ...
        'Convert that file to the fixed Burgers, coupled-system, heat or porous-medium problem before importing; no file was modified.']);
end
end
