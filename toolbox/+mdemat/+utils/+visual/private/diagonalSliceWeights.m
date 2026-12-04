function [weights,distance]=diagonalSliceWeights(view,count)
%DIAGONALSLICEWEIGHTS Geometry-only interpolation on a disconnected 2-D view.
% Each display cell supplies its own traces, including both endpoints. NaN
% rows separate cells so a DG jump is never joined or averaged. Rectangular
% samples use bilinear interpolation; triangular samples use barycentric
% interpolation. This describes displayed nodal data, not a PDE projection.
x=view.Coordinates;faces=view.Connectivity;
if size(x,1)~=2||~ismember(size(faces,2),[3,4])
    error('mdemat:tools:visual:IncompatibleView', ...
        'A point-view diagonal requires two-dimensional display triangles or rectangles.');
end
lower=min(x,[],2);upper=max(x,[],2);width=upper-lower;
if any(width<=0)
    error('mdemat:tools:visual:InsufficientGrid','A diagonal needs nonzero extent in both coordinates.');
end
% Normalized coordinates avoid tiny/translated-domain determinant scaling.
x=(x-lower)./width;
grid=linspace(0,1,count);rowParts=cell(size(faces,1),1);
columnParts=rowParts;valueParts=rowParts;distanceParts=rowParts;rows=0;
for f=1:size(faces,1)
    ids=faces(f,:);vertices=x(:,ids);pieces={ids};
    rectangular=size(faces,2)==4;
    if rectangular
        lo=min(vertices,[],2);hi=max(vertices,[],2);
        rectangular=all(hi>lo)&&all(min(abs(vertices-lo),abs(vertices-hi))<=64*eps,'all');
        if ~rectangular,pieces={ids([1,2,3]),ids([1,3,4])};end
    end
    rr=[];cc=[];vv=[];dd=[];
    for p=1:numel(pieces)
        nodes=pieces{p};vertices=x(:,nodes);
        if rectangular
            left=max([0;lo]);right=min([1;hi]);
            if right<=left,continue;end
            t=unique([left,grid(grid>left&grid<right),right]);
            a=(t-lo(1))/(hi(1)-lo(1));b=(t-lo(2))/(hi(2)-lo(2));
            basis=zeros(numel(nodes),numel(t));
            for v=1:numel(nodes)
                if abs(vertices(1,v)-lo(1))<=64*eps,wa=1-a;else,wa=a;end
                if abs(vertices(2,v)-lo(2))<=64*eps,wb=1-b;else,wb=b;end
                basis(v,:)=wa.*wb;
            end
        else
            A=vertices(:,1);B=vertices(:,2)-A;C=vertices(:,3)-A;
            determinant=B(1)*C(2)-B(2)*C(1);
            if determinant==0,continue;end
            offset=[(-A(1)*C(2)+A(2)*C(1));(-B(1)*A(2)+B(2)*A(1))]/determinant;
            slope=[C(2)-C(1);B(1)-B(2)]/determinant;
            offset=[1-sum(offset);offset];slope=[-sum(slope);slope];
            left=0;right=1;
            for v=1:3
                if slope(v)>0,left=max(left,-offset(v)/slope(v));
                elseif slope(v)<0,right=min(right,-offset(v)/slope(v));
                elseif offset(v)<-64*eps,left=1;right=0;end
            end
            if right<=left,continue;end
            t=unique([left,grid(grid>left&grid<right),right]);
            basis=offset+slope*t;
        end
        n=numel(t);indices=rows+(1:n);
        rr=[rr;repelem(indices(:),numel(nodes))]; %#ok<AGROW>
        cc=[cc;repmat(nodes(:),n,1)]; %#ok<AGROW>
        vv=[vv;basis(:)]; %#ok<AGROW>
        dd=[dd,(t-.5)*norm(width),NaN]; %#ok<AGROW>
        rows=rows+n+1;
    end
    rowParts{f}=rr;columnParts{f}=cc;valueParts{f}=vv;distanceParts{f}=dd;
end
distance=[distanceParts{:}];
weights=sparse(vertcat(rowParts{:}),vertcat(columnParts{:}),vertcat(valueParts{:}),rows,size(x,2));
end
