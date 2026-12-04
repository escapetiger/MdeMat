function value=plasmaWaveNumber(config,options)
%PLASMAWAVENUMBER Derive the fundamental mode from the resolved physical box.
value=options.waveNumber;
if isempty(value)
    value=2*pi/config.L;
    if endsWith(string(config.id),"i"),value=pi/config.L;end
end
end
