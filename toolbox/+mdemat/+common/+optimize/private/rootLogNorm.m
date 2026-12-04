function value = rootLogNorm(vector,scale,operation)
%ROOTLOGNORM log(norm(vector./scale,2)) without overflowing complex modulus.
r = double(abs(real(vector(:))));
i = double(abs(imag(vector(:))));
pivot = max(r,i);
active = pivot ~= 0;
value = -Inf;
if ~any(active), return; end
logs = log(pivot(active))+.5*log((r(active)./pivot(active)).^2+ ...
    (i(active)./pivot(active)).^2);
if nargin>=3&&operation=="multiply",logs=logs+log(scale(active));
else,logs=logs-log(scale(active));end
maximum = max(logs);
value = maximum+.5*log(sum(exp(2*(logs-maximum))));
end
