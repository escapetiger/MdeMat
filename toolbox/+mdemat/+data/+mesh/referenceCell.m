function topology = referenceCell(cellType)
%REFERENCECELL Vertices and vertex-defined entities of an affine cell.
% Tensor vertices use binary ordering (first coordinate varies fastest).
% Edges have increasing vertex IDs; quadrilaterals use a canonical cycle.
cellType=lower(string(cellType));
switch cellType
    case {"interval","line","segment"}
        cellType="interval"; d=1; simplex=false;
    case {"triangle","tri"}
        cellType="triangle"; d=2; simplex=true;
    case {"tetrahedron","tetra"}
        cellType="tetrahedron"; d=3; simplex=true;
    case {"quadrilateral","quad","rectangle"}
        cellType="quadrilateral"; d=2; simplex=false;
    case {"hexahedron","hex","box"}
        cellType="hexahedron"; d=3; simplex=false;
    otherwise
        error('mdemat:mesh:CellType','Unsupported reference cell %s.',cellType);
end
entities=cell(1,d+1);
if simplex
    vertices=[zeros(d,1),eye(d)];
    for k=0:d
        combinations=nchoosek(1:d+1,k+1);
        entities{k+1}=mat2cell(combinations,ones(size(combinations,1),1),k+1).';
    end
    type="simplex";
else
    vertices=zeros(d,2^d);
    for a=1:d
        vertices(a,:)=bitget(0:2^d-1,a)-0.5;
    end
    for k=0:d
        if k==0,freeSets=zeros(1,0);else,freeSets=nchoosek(1:d,k);end
        rows={};
        for f=1:size(freeSets,1)
            % NCHOOSEK supplies sorted, distinct axes (including the empty
            % zero-dimensional set), so deletion gives the row complement.
            free=freeSets(f,:);fixed=1:d;fixed(free)=[];
            for b=0:2^numel(fixed)-1
                mask=true(1,2^d);
                for j=1:numel(fixed)
                    mask=mask & vertices(fixed(j),:)==bitget(b,j)-0.5;
                end
                ids=find(mask);
                if k==2
                    % A cyclic face starts at its smallest vertex and its
                    % smaller adjacent vertex, independent of ambient axes.
                    ids=ids([1,2,4,3]);
                end
                rows{end+1}=ids; %#ok<AGROW>
            end
        end
        if ~isempty(rows)
            keys=cellfun(@(v)sum(2.^(v-1)),rows);
            [~,order]=sort(keys); rows=rows(order);
        end
        entities{k+1}=rows;
    end
    type="tensor";
end
topology=struct('CellType',cellType,'NDims',d,'Type',type, ...
    'Vertices',vertices,'Entities',{entities});
end
