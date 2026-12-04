function recipe = bellRecipe(cellType)
%BELLELEMENT Physical triangle Bell space: P5 with cubic normal edge traces.
arguments
    cellType = "triangle"
end
r=mdemat.common.fem.vertexJetRecipe(cellType,"Bell");
r.EmbeddedSubdegree=4; r.EmbeddedSuperdegree=5; r.Constraints="bell";
r.DegreeConvention="fixedBellSubdegree4Superdegree5";
recipe=r;
end
