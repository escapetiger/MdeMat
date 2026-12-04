function term=fdmTerm(plan,axis,order)
requested=zeros(1,plan.Grid.NDims);requested(axis)=order;
term=find(all(plan.Orders==requested,2),1);
if isempty(term),error('mdemat:fdm:MissingDerivative','Plan does not contain the required unmixed derivative.');end
end
