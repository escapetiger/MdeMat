function data=methodData(name,options)
%METHODDATA Pure time-discretization coefficients, without mutable clocks.
% The Heun entry uses the two-stage Ralston tableau.
arguments
    name (1,1) string
    options.tableau (1,1) struct = struct()
end
name=lower(erase(erase(name,"Integrator"),"integrator"));
data=struct('Name',name,'Family',"erk",'Order',NaN,'A',[],'b',[],'c',[], ...
    'AI',[],'AE',[],'bI',[],'bE',[],'Steps',1);
switch name
    case "fe",data.Order=1;data.A=0;data.b=1;data.c=0;
    case "emp",data.Order=2;data.A=[0,0;1/2,0];data.b=[0,1];data.c=[0,1/2];
    case "heun",data.Order=2;data.A=[0,0;2/3,0];data.b=[1/4,3/4];data.c=[0,2/3];
    case "ssprk2",data.Order=2;data.A=[0,0;1,0];data.b=[1/2,1/2];data.c=[0,1];
    case "ssprk3",data.Order=3;data.A=[0,0,0;1,0,0;1/4,1/4,0];data.b=[1/6,1/6,2/3];data.c=[0,1,1/2];
    case "exrk4",data.Order=4;data.A=[0,0,0,0;1/2,0,0,0;0,1/2,0,0;0,0,1,0];data.b=[1/6,1/3,1/3,1/6];data.c=[0,1/2,1/2,1];
    case "be",data.Order=1;data.Family="dirk";data.A=1;data.b=1;data.c=1;
    case "imp",data.Order=2;data.Family="dirk";data.A=1/2;data.b=1;data.c=1/2;
    case "sdirk2"
        g=1-sqrt(2)/2;data.Order=2;data.Family="dirk";data.A=[g,0;1-g,g];data.b=[1-g,g];data.c=[g,1];
    case "sdirk3"
        g=0.435866521508459;a=-3/2*g^2+4*g-1/4;b=3/2*g^2-5*g+5/4;
        data.Order=3;data.Family="dirk";data.A=[g,0,0;(1-g)/2,g,0;a,b,g];data.b=[a,b,g];data.c=[g,(1+g)/2,1];
    case "sdirk4"
        data.Order=4;data.Family="dirk";data.A=[1/4,0,0,0,0;1/2,1/4,0,0,0;17/50,-1/25,1/4,0,0;371/1360,-137/2720,15/544,1/4,0;25/24,-49/48,125/16,-85/12,1/4];
        data.b=data.A(end,:);data.c=[1/4,3/4,11/20,1/2,1];
    case "esdirk3"
        g=(3+sqrt(3))/6;a=(1-2*g)/(4*g);b2=1/(12*(1-2*g)*g);b3=(1-3*g)/(3*(1-2*g));
        data.Order=3;data.Family="dirk";data.A=[0,0,0;g,g,0;1-g-a,a,g];data.b=[1-b2-b3,b2,b3];data.c=[0,2*g,1];
    case {"bdf2","bdf3"}
        data.Family="bdf";data.Steps=str2double(extractAfter(name,"bdf"));data.Order=data.Steps;
    case "ars111"
        data.Family="imex";data.Order=1;data.c=[0,1];data.AE=[0,0;1,0];data.bE=[1,0];data.AI=1;data.bI=1;
    case "ars222"
        g=1-sqrt(2)/2;d=1-1/(2*g);data.Family="imex";data.Order=2;data.c=[0,g,1];
        data.AE=[0,0,0;g,0,0;d,1-d,0];data.bE=[d,1-d,0];data.AI=[g,0;1-g,g];data.bI=[1-g,g];
    case "ars443"
        data.Family="imex";data.Order=3;data.c=[0,1/2,2/3,1/2,1];
        data.AE=[0,0,0,0,0;1/2,0,0,0,0;11/18,1/18,0,0,0;5/6,-5/6,1/2,0,0;1/4,7/4,3/4,-7/4,0];
        data.bE=[1/4,7/4,3/4,-7/4,0];data.AI=[1/2,0,0,0;1/6,1/2,0,0;-1/2,1/2,1/2,0;3/2,-3/2,1/2,1/2];data.bI=data.AI(end,:);
    case {"exrk","dirk","imexrk"}
        fields=fieldnames(options.tableau);
        allowed={'A','b','c','AI','AE','bI','bE','Order'};
        if isempty(fields)||~all(ismember(fields,allowed)),error('mdemat:ode:InvalidTableau','Supply explicit finite tableau fields.');end
        for k=1:numel(fields),data.(fields{k})=options.tableau.(fields{k});end
        if name=="exrk",data.Family="erk";elseif name=="dirk",data.Family="dirk";else,data.Family="imex";end
    otherwise,error('mdemat:ode:UnknownMethod','Unknown ordinary differential method %s.',name);
end
if data.Family=="bdf",return;end
s=numel(data.c);
if ~isnumeric(data.c)||~isreal(data.c)||~isrow(data.c)||any(~isfinite(data.c))||s<1
    error('mdemat:ode:InvalidTableau','Stage abscissas must be a finite real row.');
end
if data.Family=="imex"
    valid=isequal(size(data.AI),[s-1,s-1])&&isequal(size(data.AE),[s,s])&&isequal(size(data.bI),[1,s-1])&&isequal(size(data.bE),[1,s]);
    arrays={data.AI,data.AE,data.bI,data.bE};
    if valid,valid=~any(triu(data.AI,1)~=0,'all')&&~any(triu(data.AE,0)~=0,'all');end
else
    valid=isequal(size(data.A),[s,s])&&isequal(size(data.b),[1,s]);arrays={data.A,data.b};
    if valid,valid=~any(triu(data.A,double(data.Family=="dirk"))~=0,'all');end
end
for k=1:numel(arrays),valid=valid&&isfloat(arrays{k})&&isreal(arrays{k})&&all(isfinite(arrays{k}),'all');end
if ~valid,error('mdemat:ode:InvalidTableau','Coefficients do not match the declared triangular family.');end
end
