classdef FlowInterface
% Interface for Fokker-Planck operators given a velocity gradient (Du or 
% Du(t)), with potential restricted subspace using index set I.
%
% The discretized Fokker-Planck equation is
%
%   db/dt = -Dr*diag(L2) b - W(t) b + beta*SE(t) b
% where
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
            if obj.isConstant
                y = -Dr*obj.L2.*x + obj.rate*(-obj.W*x + beta*(obj.SE*x));
                return;
            end
            [w, d] = obj.coef(t);
            y = -Dr*obj.L2.*x;
            for k = 1:3, y = y-obj.rate*w(k)*(obj.iL{k}*x); end
            for m = 1:5, y = y+obj.rate*beta*d(m)*(obj.S{m}*x); end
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
