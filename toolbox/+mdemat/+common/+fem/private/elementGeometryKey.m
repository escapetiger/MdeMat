function key=elementGeometryKey(g)
key=struct('Jacobian',g.Jacobian,'Entities',{{}});
for k=1:numel(g.Entities)
    for e=1:numel(g.Entities{k})
        entity=g.Entities{k}{e};
        physicalEmbedding=[];
        if isfield(entity,'PhysicalEmbeddingJacobian'),physicalEmbedding=entity.PhysicalEmbeddingJacobian;end
        key.Entities{end+1}=struct('ReferenceVertices',entity.ReferenceVertices, ...
            'PhysicalEdges',entity.Vertices-entity.Vertices(:,1), ...
            'TangentFrame',entity.TangentFrame,'Normal',entity.Normal, ...
            'Type',entity.Type,'Dimension',entity.Dimension, ...
            'PhysicalEmbeddingJacobian',physicalEmbedding);
    end
end
end
