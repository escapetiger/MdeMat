function value=catalogueSourceStamp(next)
%CATALOGUESOURCESTAMP Last inspected production identity; never owns resources.
persistent current
if isempty(current),current="";end
if nargin>0,current=string(next);end
value=current;
end
