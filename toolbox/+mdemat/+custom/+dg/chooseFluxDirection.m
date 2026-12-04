function direction=chooseFluxDirection(mesh)
%CHOOSEFLUXDIRECTION Deterministic LDG trace bias, independent of mesh data.
% Grid retains its diagonal direction. Simplex meshes use the first unit
% trial direction separated from every facet normal by 128 machine eps.
d=mesh.NDims;
if isa(mesh,'mdemat.data.mesh.Grid')
    direction=ones(d,1)/sqrt(d); return
end
if d==1, direction=1; return; end
normals=cell(1,d+1);
for face=1:d+1
    normals{face}=mesh.computeOutwardNormals((1:mesh.NElements).',face);
end
normals=cat(2,normals{:});
for trial=1:1024
    candidate=cos((1:d).'*(trial+sqrt(2)))+sin((1:d).'*(trial+sqrt(3)));
    candidate=candidate/norm(candidate);
    if all(abs(normals.'*candidate)>128*eps)
        direction=candidate; return
    end
end
error('mdemat:dg:DirectionNotResolved','No numerically separated LDG facet direction was found.');
end
