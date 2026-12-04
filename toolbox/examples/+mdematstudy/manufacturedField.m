function [u,G]=manufacturedField(X,t)
%MANUFACTUREDFIELD exp(-t)*(1+.2*prod_j sin(2*pi*x_j)) and physical gradient.
% X is dimensions-by-points, u is 1-by-points and G has the same shape as X.
arguments
    X double {mustBeReal,mustBeFinite}
    t (1,1) double {mustBeReal,mustBeFinite}
end
if ~ismatrix(X)||isempty(X)||size(X,1)>3
    error('mdemat:study:Coordinates','Expected one to three physical coordinate rows.');
end
sine=sin(2*pi*X);u=exp(-t)*(1+.2*prod(sine,1));
if nargout<2,return;end
d=size(X,1);G=zeros(size(X));
for j=1:d
    others=[1:j-1,j+1:d];
    G(j,:)=.4*pi*exp(-t)*cos(2*pi*X(j,:)).*prod(sine(others,:),1);
end
end
