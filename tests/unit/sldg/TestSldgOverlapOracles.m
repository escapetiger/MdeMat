classdef TestSldgOverlapOracles < matlab.unittest.TestCase
    % Conservative source selection is checked through the public transfer.
    methods (Test)
        function intervalsMatchOverlapWithReorderedSourceCells(test)
            x=axisNodes(129);ne=numel(x)-1;
            line=mdemat.data.mesh.Triangulation(x(:),flipud([(1:ne).',(2:ne+1).']));
            line.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(line,[0,1]));
            meshes={mdemat.data.mesh.Grid({x}),line};
            for k=1:numel(meshes)
                space=mdemat.common.fem.Space(meshes{k},mdemat.common.fem.modalElement("interval",0));
                order=1:ne;if k==2,order=ne:-1:1;end
                for periodic=[false,true]
                    boundary='dirichlet';if periodic,boundary='periodic';end
                    assembly=mdemat.custom.sldg.SemiLagrangianAssembly(space,boundary);
                    for displacement=[.013,-1.037]
                        T=assembly.assembleMatrix(displacement,1,0);
                        expected=intervalOverlap(x,displacement,periodic);
                        test.verifyEqual(full(T),expected(order,order),AbsTol=2e-11);
                    end
                end
            end
        end

        function twoDimensionalBoxesMatchTensorOverlap(test)
            x=axisNodes(13);y=axisNodes(10);delta=[.031;-.047];
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({x,y}), ...
                mdemat.common.fem.modalElement("quadrilateral",0));
            assembly=mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
            actual=assembly.assembleMatrix(delta,1,0);
            expected=kron(intervalOverlap(y,delta(2),true),intervalOverlap(x,delta(1),true));
            test.verifyEqual(full(actual),expected,AbsTol=3e-11);
        end

        function threeDimensionalBoxesMatchTensorOverlap(test)
            x=axisNodes(8);y=axisNodes(4);z=axisNodes(4);delta=[.029;-.037;.041];
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({x,y,z}), ...
                mdemat.common.fem.modalElement("hexahedron",0));
            assembly=mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
            actual=assembly.assembleMatrix(delta,1,0);
            expected=kron(intervalOverlap(z,delta(3),true), ...
                kron(intervalOverlap(y,delta(2),true),intervalOverlap(x,delta(1),true)));
            test.verifyEqual(full(actual),expected,AbsTol=8e-11);
        end
    end
end

function x=axisNodes(count)
x=(0:count)/count;x(2:end-1)=x(2:end-1)+.1/count*sin(1:count-1);
end

function T=intervalOverlap(x,displacement,periodic)
% Independent finite-volume intersection lengths, without any spatial index,
% finite-element tabulation, clipping routine or sparse assembly operation.
length=x(end)-x(1);images=0;
if periodic
    displacement=mod(displacement,length);
    if displacement>length/2,displacement=displacement-length;end
    images=-1:1;
end
[a,c]=ndgrid(x(1:end-1));[b,d]=ndgrid(x(2:end));T=zeros(size(a));
for image=images
    shifted=displacement+image*length;
    T=T+max(0,min(b,d+shifted)-max(a,c+shifted))./(b-a);
end
end
