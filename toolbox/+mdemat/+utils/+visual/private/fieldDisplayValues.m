function values=fieldDisplayValues(values,mode)
%FIELDDISPLAYVALUES Apply the explicit complex display policy to numeric data.
if ~isreal(values)
    switch mode
        case 'real',values=real(values);
        case 'imag',values=imag(values);
        case 'abs',values=abs(values);
        case 'phase',values=angle(values);
        otherwise,error('mdemat:tools:visual:ComplexDisplayRequired','Choose an explicit complex display.');
    end
end
if issparse(values),values=full(values);end
if any(isinf(values(:)))
    error('mdemat:tools:visual:InfiniteValues','Infinite values cannot define a physical display range.');
end
end
