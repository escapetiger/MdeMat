function geometry = referenceCellGeometry(cellType)
%REFERENCECELLGEOMETRY Exact affine identity geometry with canonical entities.
t=mdemat.data.mesh.referenceCell(cellType); d=t.NDims; entities=cell(1,d+1);
for k=0:d
    entities{k+1}=cell(size(t.Entities{k+1}));
    for e=1:numel(t.Entities{k+1})
        ids=t.Entities{k+1}{e}; v=t.Vertices(:,ids);
        record=struct('VertexIds',ids,'Vertices',v,'ReferenceVertices',v, ...
            'Dimension',k,'Type',t.Type,'TangentFrame',zeros(d,k),'Normal',zeros(d,1));
        if k>0
            [~,~,A]=mdemat.common.fem.entityEmbedding(record,zeros(k,1));
            [Q,~]=qr(A,0);
            % Fix QR signs to the ordered entity coordinate directions.
            for a=1:k
                if dot(Q(:,a),A(:,a))<0, Q(:,a)=-Q(:,a); end
            end
            record.TangentFrame=Q;
        end
        if k==d-1
            if d==1
                record.Normal=1;
            elseif d==2
                record.Normal=[-Q(2,1);Q(1,1)];
            else
                record.Normal=cross(Q(:,1),Q(:,2));
            end
        end
        entities{k+1}{e}=record;
    end
end
geometry=struct('Origin',zeros(d,1),'Jacobian',eye(d),'Determinant',1, ...
    'Vertices',t.Vertices,'CellId',1,'Entities',{entities});
end
