function filter=createModalFilter(kind,options)
%CREATEMODALFILTER Construction-only mapping to a real mathematical method.
arguments
    kind (1,1) string {mustBeMember(kind,["hou-li","tc","quasi-tc"])}
    options.beta (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=36
    options.gamma (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=36
    options.cutoff (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=2/3
    options.timeScale (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=1
end
switch kind
    case "hou-li",filter=mdemat.common.spm.HouLiFilter(beta=options.beta,gamma=options.gamma,cutoff=options.cutoff);
    case "tc",filter=mdemat.common.spm.TimeConsistentFilter(beta=options.beta,gamma=options.gamma,cutoff=options.cutoff,timeScale=options.timeScale);
    case "quasi-tc",filter=mdemat.common.spm.QuasiTimeConsistentFilter(beta=options.beta,gamma=options.gamma,cutoff=options.cutoff,timeScale=options.timeScale);
end
end
