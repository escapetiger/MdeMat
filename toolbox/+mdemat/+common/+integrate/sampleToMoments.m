function moments = sampleToMoments(values,basis,weights)
%SAMPLETOMOMENTS b_i=sum_q w_q*conj(phi_i(x_q))*u_q.
% BASIS is modes-by-points; VALUES has points on its first axis. Real signed
% weights are allowed: this contraction alone does not define a norm.
arguments
    values {mustBeNumeric,mustBeFinite}
    basis (:,:) {mustBeNumeric,mustBeFinite}
    weights {mustBeNumeric,mustBeReal,mustBeFinite}
end
count=numel(weights);
if ~isvector(weights)||size(basis,2)~=count
    error('mdemat:integrate:SampleShape','Basis columns must match quadrature weights.');
end
if isvector(values)&&numel(values)==count,values=values(:);end
if size(values,1)~=count,error('mdemat:integrate:SampleShape','Samples require points on the first axis.');end
shape=size(values);
moments=(conj(basis).*reshape(weights,1,[]))*reshape(values,count,[]);
moments=reshape(moments,[size(basis,1),shape(2:end)]);
end
