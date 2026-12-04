classdef RadiationScheme < mdemat.custom.execution.MolScheme
    % RADIATIONSCHEME Base class for all schemes solving radiation
    % transport equations.
    %
    %   RadiationScheme implements a numerical scheme for solving radiative
    %   transfer equation. This base class defines the basic validation and
    %   parse logic of configuration struct.
    %
    % See also:
    %   mdemat.custom.execution.MolScheme

    methods
        function obj = RadiationScheme(varargin)
            obj@mdemat.custom.execution.MolScheme(varargin{:});
            obj.completeConstruction('mdemat.application.radiation.RadiationScheme');
        end

        function assertComponentIdentity(obj,fine,coarse,field)
            switch field
                case 'U'
                    mdemat.custom.kinetic.assertCompatibleModes(fine.VDisc.Lhs,coarse.VDisc.Lhs);
                case 'G'
                    mdemat.custom.kinetic.assertCompatibleModes(fine.VDisc.Rhs,coarse.VDisc.Rhs);
                case 'F'
                    if ~isequaln(fine.VRhsNodes,coarse.VRhsNodes)
                        error('mdemat:execution:assessState:ComponentBasis', ...
                            'Kinetic sample fields require common physical velocity nodes.');
                    end
                otherwise
                    assertComponentIdentity@mdemat.custom.execution.MolScheme(obj,fine,coarse,field);
            end
        end
    end

    methods (Access = protected)
        function keys=nonModelConfigurationKeys(obj)
            keys=[nonModelConfigurationKeys@mdemat.custom.execution.MolScheme(obj),{'eId','errorTypes','exact','components'}];
        end

        function obj = setup(obj)
            obj.DefaultExactField="F";
            % SETUP Setup default configuration options for radiation
            % schemes.

            %< Call parent setup
            obj = setup@mdemat.custom.execution.MolScheme(obj);
            mdemat.custom.execution.defineStudyInputs(obj,'radiation');

            %< Initial and boundary conditions
            obj.addConfig('ic', default=[], ...
                validator=@(x) isempty(x) || isa(x, 'function_handle') || ...
                    (isnumeric(x) && isscalar(x)));
            obj.addConfig('bc', default=[], ...
                validator=@(x) true);

            %< Time stepping
            obj.addConfig('cfl', default=0.5, ...
                validator=@(x) isempty(x) || (isscalar(x) && x > 0));
            obj.addConfig('dt', default=[], ...
                validator=@(x) isempty(x) || (isscalar(x) && x > 0));

            %< Scaling parameter
            obj.addConfig('epsilon', default=1, ...
                validator=@(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x) && x > 0);

            %< Physical coefficients
            obj.addConfig('scattering', default=[], ...
                validator=@(x) isnumeric(x) || isa(x, 'function_handle') || isempty(x));
            obj.addConfig('absorption', default=[], ...
                validator=@(x) isnumeric(x) || isa(x, 'function_handle') || isempty(x));
            obj.addConfig('source', default=[], ...
                validator=@(x) isnumeric(x) || isa(x, 'function_handle') || isempty(x));

            %< Discretization options
            obj.addConfig('vDimReduction', default='symmetry', ...
                validator=@(x) ismember(x, {'', 'symmetry', 'topology'}));

            %< Analysis and visualization
            obj.addConfig('eId', default='Radiation', ...
                validator=@(x) (ischar(x) || isstring(x)));
            obj.addConfig('errorTypes', default={'L1', 'L2', 'max'}, ...
                validator=@(x) iscell(x) && all(cellfun(@(y) ischar(y) || isstring(y), x)));
            obj.addConfig('exact', default=[], ...
                validator=@(x) isstruct(x) || isa(x, 'function_handle') || isempty(x));
            obj.addConfig('components', default=struct('U', [], 'G', [], 'F', 1), ...
                validator=@(x) isstruct(x) && all(structfun(@(y) isempty(y) || isnumeric(y) && isscalar(y) && (y > 0), x)));
        end

        function obj = configure(obj)
            % CONFIGURE Generate radiation-specific configuration
            % dependencies.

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
