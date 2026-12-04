classdef DiffusionScheme < mdemat.custom.execution.MolScheme
    % DIFFUSIONSCHEME Base class for all schemes solving diffusion
    % equations.
    %
    %   DiffusionScheme implements a numerical scheme for solving diffusion
    %   equations. This base class defines the basic validation and parse
    %   logic of configuration struct.
    %
    % See also:
    %   mdemat.custom.execution.MolScheme
    
    properties (SetAccess = protected)
        Diffusivity = [] % Validated constant coercive tensor for the actual dimension
    end

    methods
        function obj = DiffusionScheme(varargin)
            obj@mdemat.custom.execution.MolScheme(varargin{:});
            obj.completeConstruction('mdemat.application.parabolic.DiffusionScheme');
        end

    end

    methods (Access = protected)
        function keys=nonModelConfigurationKeys(obj)
            keys=[nonModelConfigurationKeys@mdemat.custom.execution.MolScheme(obj),{'eId','errorTypes','exact','components'}];
        end

        function obj = setup(obj)
            obj.DefaultExactField="U";
            % SETUP Setup default configuration options for diffusion schemes.
            
            %< Call parent setup
            obj = setup@mdemat.custom.execution.MolScheme(obj);
            
            %< Add diffusion-specific required configuration options
            obj.addConfig('diffusion', default=[], ...
                validator=@(x) ismatrix(x) && isnumeric(x) && isreal(x) && all(isfinite(x),'all'));
            obj.addConfig('cfl', default=0.5, ...
                validator=@(x) isempty(x) || (isnumeric(x) && isscalar(x) && isfinite(x) && x > 0));
            obj.addConfig('ic', default=[], ...
                validator=@(x) isa(x,'function_handle') || isnumeric(x) && ~isempty(x) && all(isfinite(x),'all'));
            obj.addConfig('bc', default=[], ...
                validator=@(x) true);
            obj.addConfig('eId', default='Diffusion', ...
                validator=@(x) (ischar(x) || isstring(x)));
            obj.addConfig('errorTypes', default={'L1', 'L2', 'max'}, ...
                validator=@(x) iscell(x) && all(cellfun(@(y) ischar(y) || isstring(y), x)));
            obj.addConfig('exact', default=[], ...
                validator=@(x) isa(x, 'function_handle') || isempty(x));
            obj.addConfig('components', default=struct('U', 1), ...
                validator=@(x) isstruct(x) && all(structfun(@(y) isempty(y) || isnumeric(y) && isscalar(y) && (y > 0), x)));
        end    

        function obj = configure(obj)
            % CONFIGURE Generate diffusion-specific configuration dependencies.
            
            %< Call parent configure
            obj = configure@mdemat.custom.execution.MolScheme(obj);
            
            %< Determine boundary condition type
            if isempty(obj.Config.bc)
                obj.setDerived('bcType', 'periodic');
            else
                obj.setDerived('bcType', 'dirichlet');
            end

        end

    end
end
