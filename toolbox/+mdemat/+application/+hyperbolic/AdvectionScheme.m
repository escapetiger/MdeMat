classdef AdvectionScheme < mdemat.custom.execution.MolScheme
    % ADVECTIONSCHEME Base class for all schemes solving advection
    % equations.
    %
    %   AdvectionScheme implements a numerical scheme for solving advection
    %   equations. This base class defines the basic validation and parse
    %   logic of configuration struct.
    %
    % See also:
    %   mdemat.custom.execution.MolScheme

    properties (SetAccess = protected)
        Velocity = [] % Validated constant physical velocity, one entry per dimension
    end

    methods
        function obj = AdvectionScheme(varargin)
            obj@mdemat.custom.execution.MolScheme(varargin{:});
            obj.completeConstruction('mdemat.application.hyperbolic.AdvectionScheme');
        end

    end

    methods (Access = protected)
        function keys=nonModelConfigurationKeys(obj)
            keys=[nonModelConfigurationKeys@mdemat.custom.execution.MolScheme(obj),{'eId','errorTypes','exact','components'}];
        end

        function obj = setup(obj)
            obj.DefaultExactField="U";
            % SETUP Setup default configuration options for advection
            % schemes.
            
            %< Call parent setup
            setup@mdemat.custom.execution.MolScheme(obj);

            %< Add advection-specific required configuration options
            obj.addConfig('advection', default=[], ...
                validator=@(x) isnumeric(x) && isreal(x) && isvector(x) && all(isfinite(x),'all'));
            obj.addConfig('cfl', default=0.5, ...
                validator=@(x) isempty(x) || (isnumeric(x) && isscalar(x) && isfinite(x) && x > 0));
            obj.addConfig('ic', default=[], ...
                validator=@(x) isa(x,'function_handle') || isnumeric(x) && ~isempty(x) && all(isfinite(x),'all'));
            obj.addConfig('bc', default=[], ...
                validator=@(x) true);
            obj.addConfig('eId', default='Advection', ...
                validator=@(x) (ischar(x) || isstring(x)));
            obj.addConfig('errorTypes', default={'L1', 'L2', 'max'}, ...
                validator=@(x) iscell(x) && all(cellfun(@(y) ischar(y) || isstring(y), x)));
            obj.addConfig('exact', default=[], ...
                validator=@(x) isa(x, 'function_handle') || isempty(x));
            obj.addConfig('components', default=struct('U', 1), ...
                validator=@(x) isstruct(x) && all(structfun(@(y) isempty(y) || isnumeric(y) && isscalar(y) && (y > 0), x)));
        end    

        function obj = configure(obj)
            % CONFIGURE Generate advection-specific configuration
            % dependencies.
            
            %< Call parent configure
            configure@mdemat.custom.execution.MolScheme(obj);
            
            %< Determine boundary condition type
            if isempty(obj.Config.bc)
                obj.setDerived('bcType', 'periodic');
            else
                obj.setDerived('bcType', 'dirichlet');
            end

        end

    end
end
