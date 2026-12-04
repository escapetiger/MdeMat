function verifyOptionsBinding(actual,reviewed)
%VERIFYOPTIONSBINDING Reject changed data between review, queue and execution.
required={'EntrySHA256','DefaultSHA256','File','FileSHA256','Effective','ExplicitKeys'};
assert(isstruct(reviewed)&&isscalar(reviewed)&&all(isfield(reviewed,required)), ...
    'mdemat:experiment:ConfigurationIdentity','The reviewed option identity is incomplete.');
for name=required
    assert(isequaln(actual.(name{1}),reviewed.(name{1})), ...
        'mdemat:experiment:ConfigurationChanged', ...
        'The reviewed configuration changed (%s). Refresh the options and start a new experiment.',name{1});
end
end
