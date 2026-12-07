classdef FlowInterface
% Interface for Fokker-Planck operators given a velocity gradient (Du or 
% Du(t)), with potential restricted subspace using index set I.
%
% The discretized Fokker-Planck equation is
%
%   db/dt = rhs(t, b) = -Dr*diag(L2) b - W(t) b + beta*SE(t) b
%
% where
%
%   W(t)  = w(t) . iL = wx(t) iLx + wy(t) iLy + wz(t) iLz
%   SE(t) = sum_{m=-2...2} d_{2,m}(t) S^{(2,m)}
%   w(t)  = 1/2 curl(u)
%
% The discretization uses real spherical harmonics up to Lmax.

    properties
        rate (1,1) double {mustBeNonnegative, mustBeFinite} = 1
    end

    properties (SetAccess = private)
        Lmax         % truncation
        I            % basis indices (xz-planar subset for 2x2, else 1:N)
        isConstant   % numeric Du vs Du(t)
        L2           % l(l+1) on I (column)
        W; SE        % assembled on I (for constant flow only)
        coef         % t -> (w, d)    (for time-dependent flow only)
        iL; S        % operators on I (for time-dependent flow only)
    end

    methods
        function obj = FlowInterface(Du, ops)
            % Input
            %   Du:  Velocity gradient (Du(i,j) = du_j/dx_i), 2x2 (xz) or
            %        3x3, either constant or function of time
            %   ops: Operator collection
            obj.Lmax = ops.Lmax;
            obj.isConstant = isnumeric(Du);
            if obj.isConstant
                [w, d, planar] = flow_coefficients(Du);
            else
                [~, ~, planar] = flow_coefficients(Du(0));
                obj.coef = @(t) flow_coefficients(Du(t));
            end
            if planar
                obj.I = plane_indices(ops.Lmax);
            else
                obj.I = 1:idx(ops.Lmax, ops.Lmax, ops.Lmax);
            end
            obj.L2 = ops.L2(obj.I);
            iL = cellfun(@(A) A(obj.I,obj.I), ops.iL, 'UniformOutput', false);
            S  = cellfun(@(A) A(obj.I,obj.I), ops.S,  'UniformOutput', false);
            if obj.isConstant
                [obj.W, obj.SE] = FlowInterface.combine(iL, S, w, d);
            else
                obj.iL = iL; obj.S = S;
            end
        end

        function A = jacobian(obj, t, Dr, beta, n)
            % Input
            %   t:      Time point
            %   Dr:     Rotational diffusion rate (L2 pre-factor)
            %   beta:   Bretherton parameter
            %   n (optional):   Subsystem size, else total
            % Output
            %   A   n x n   Jacobian of system (sparse matrix)
            if nargin < 5, n = numel(obj.L2); end
            k = 1:n;
            if obj.isConstant
                Wl = obj.W; SEl = obj.SE;
            else
                [w, d] = obj.coef(t);
                [Wl, SEl] = FlowInterface.combine(obj.iL,obj.S,w,d);
            end
            A = -Dr*spdiags(obj.L2(k),0,n,n) ...
                + obj.rate*(-Wl(k,k) + beta*SEl(k,k));
        end

        function y = apply(obj, t, x, Dr, beta)
            % Input
            %   t:      Time point
            %   x:      Input vector
            %   Dr:     Rotational diffusion rate (L2 pre-factor)
            %   beta:   Bretherton parameter
            % Output
            %   y   n_x   rhs(t, x)
            n = numel(x);
            k = 1:n;
            if obj.isConstant
                y = -Dr*obj.L2(k).*x ...
                    + obj.rate*(-obj.W(k,k)*x + beta*(obj.SE(k,k)*x));
                return;
            end
            [w, d] = obj.coef(t);
            y = -Dr*obj.L2(k).*x;
            for j = 1:3, y = y-obj.rate*w(j)*(obj.iL{j}(k,k)*x); end
            for m = 1:5, y = y+obj.rate*beta*d(m)*(obj.S{m}(k,k)*x); end
        end

        function obj = truncate(obj, L)
            % Input, L:     Subsytem size in terms of l
            % Output, obj:  FlowInterface for Lmax=L
            assert(mod(L, 2) == 0 && L >= 2 && L <= obj.Lmax, ...
                'FlowInterface:truncate', 'L must be even and <= %d.', obj.Lmax);
            k = 1:nnz(obj.L2 <= L*(L+1));
            obj.Lmax = L; obj.I = obj.I(k); obj.L2 = obj.L2(k);
            if obj.isConstant
                obj.W = obj.W(k,k); obj.SE = obj.SE(k,k);
            else
                obj.iL = cellfun(@(A) A(k,k), obj.iL, 'UniformOutput', false);
                obj.S  = cellfun(@(A) A(k,k), obj.S,  'UniformOutput', false);
            end
        end
    end

    methods (Static, Access = private)
        function [W, SE] = combine(iL, S, w, d)
            W  = w(1)*iL{1} + w(2)*iL{2} + w(3)*iL{3};
            SE = d(1)*S{1};
            for m = 2:5
                SE = SE + d(m)*S{m};
            end
        end
    end
end
