classdef TestFlowCoefficients < matlab.unittest.TestCase
% Tests for flow_coefficients.m
%   Convention: Du(i,j) = du_j/dx_i, w = curl(u)/2,
%   phi = 1/2 p.E.p = sum_m d(m+3) Y_{2,m},  E = sym(Du) - tr(Du)/3 I.
    properties
        tol = 1e-14;
    end

    methods (TestMethodSetup)
        function seed(~)
            rng(42);
        end
    end

    methods (Test)
        function testShapes(tc)
            [w, d, planar] = flow_coefficients(randn(3));
            tc.verifySize(w, [1 3]);
            tc.verifySize(d, [1 5]);
            tc.verifyClass(planar, 'logical');
        end

        function testRotationPerAxis(tc)
            % A single off-diagonal entry rotates about one axis:
            % Du(2,3) -> +x, Du(3,1) -> +y, Du(1,2) -> +z (and reversed -)
            cases = {[2 3], [1 0 0]; [3 2], [-1 0 0];
                     [3 1], [0 1 0]; [1 3], [0 -1 0];
                     [1 2], [0 0 1]; [2 1], [0 0 -1]};
            for k = 1:size(cases, 1)
                Du = zeros(3); Du(cases{k,1}(1), cases{k,1}(2)) = 1;
                w = flow_coefficients(Du);
                tc.verifyEqual(w, 0.5*cases{k,2}, 'AbsTol', tc.tol);
            end
        end

        function testRotationJeffery(tc)
            % Rotation part of Jeffery: w x p = -1/2 omega.p,
            % omega = Du - Du' (independent of the component formulas)
            Du = randn(3);
            w = flow_coefficients(Du);
            for k = 1:10
                p = randn(3,1); p = p/norm(p);
                tc.verifyEqual(cross(w(:), p), -0.5*(Du - Du')*p, ...
                    'AbsTol', tc.tol);
            end
        end

        function testStrainPotential(tc)
            % 1/2 p.E.p = sum_m d_{2,m} Y_{2,m}(p), real SH without
            % Condon-Shortley phase, written in Cartesian form
            Du = randn(3); Du = Du - trace(Du)/3*eye(3);
            [~, d] = flow_coefficients(Du);
            E = 0.5*(Du + Du');
            for k = 1:10
                p = randn(3,1); p = p/norm(p);
                tc.verifyEqual(d*TestFlowCoefficients.Y2(p), ...
                    0.5*p'*E*p, 'AbsTol', tc.tol);
            end
        end

        function testPureRotationAndPureStrain(tc)
            A = randn(3); A = A - A';            % antisymmetric
            [~, d] = flow_coefficients(A);
            tc.verifyEqual(d, zeros(1,5), 'AbsTol', tc.tol);
            S = randn(3); S = S + S';            % symmetric
            w = flow_coefficients(S);
            tc.verifyEqual(w, zeros(1,3), 'AbsTol', tc.tol);
        end

        function testTraceIgnored(tc)
            % The isotropic part drops out of Jeffery's equation exactly
            Du = randn(3);
            [w1, d1] = flow_coefficients(Du);
            [w2, d2] = flow_coefficients(Du + 3.7*eye(3));
            tc.verifyEqual(w2, w1, 'AbsTol', tc.tol);
            tc.verifyEqual(d2, d1, 'AbsTol', 10*tc.tol);
            [w0, d0] = flow_coefficients(eye(3));
            tc.verifyEqual([w0 d0], zeros(1,8), 'AbsTol', tc.tol);
        end

        function testLinearity(tc)
            A = randn(3); B = randn(3); a = 0.3; b = -1.7;
            [wA, dA] = flow_coefficients(A);
            [wB, dB] = flow_coefficients(B);
            [w, d] = flow_coefficients(a*A + b*B);
            tc.verifyEqual(w, a*wA + b*wB, 'AbsTol', 10*tc.tol);
            tc.verifyEqual(d, a*dA + b*dB, 'AbsTol', 10*tc.tol);
        end

        function testSimpleShearXY(tc)
            % u_x = g*y: rods rotate clockwise about z at g/2,
            % strain is pure xy-shear: d_{2,-2} = sqrt(pi/15) g
            g = 2.5; Du = zeros(3); Du(2,1) = g;
            [w, d] = flow_coefficients(Du);
            tc.verifyEqual(w, [0 0 -g/2], 'AbsTol', tc.tol);
            tc.verifyEqual(d, [sqrt(pi/15)*g 0 0 0 0], 'AbsTol', tc.tol);
        end

        function testUniaxialAndPlanarExtension(tc)
            e = 1.3;
            % Uniaxial along z: E = e diag(-1/2, -1/2, 1) -> d_{2,0} only
            [~, d] = flow_coefficients(e*diag([-0.5 -0.5 1]));
            tc.verifyEqual(d, [0 0 sqrt(pi/5)*e 0 0], 'AbsTol', tc.tol);
            % Planar in xy: E = e diag(1, -1, 0) -> d_{2,2} only
            [~, d] = flow_coefficients(e*diag([1 -1 0]));
            tc.verifyEqual(d, [0 0 0 0 2*sqrt(pi/15)*e], 'AbsTol', tc.tol);
        end

        function testPlanarEmbedding(tc)
            % 2x2 input is the xz-plane, ordered (x, z)
            D2 = randn(2); D3 = zeros(3); D3([1 3], [1 3]) = D2;
            [w2, d2, p2] = flow_coefficients(D2);
            [w3, d3, p3] = flow_coefficients(D3);
            tc.verifyTrue(p2);
            tc.verifyFalse(p3);
            tc.verifyEqual([w2 d2], [w3 d3], 'AbsTol', tc.tol);
            % y -> -y symmetry: only w_y, d_{2,0}, d_{2,1}, d_{2,2}
            tc.verifyEqual(w2([1 3]), [0 0]);
            tc.verifyEqual(d2([1 2]), [0 0]);
        end

        function testPlanarSimpleShear(tc)
            % u_x = g*z as 2x2: Du = [0 0; g 0] (rows/cols x, z)
            g = 0.8;
            [w, d] = flow_coefficients([0 0; g 0]);
            tc.verifyEqual(w, [0 g/2 0], 'AbsTol', tc.tol);
            tc.verifyEqual(d, [0 0 0 sqrt(pi/15)*g 0], 'AbsTol', tc.tol);
        end

        function testInvalidSize(tc)
            for sz = {[1 1], [2 3], [3 2], [4 4]}
                tc.verifyError(@() flow_coefficients(zeros(sz{1})), ...
                    'flow_coefficients:size');
            end
        end
    end

    methods (Static, Access = private)
        function Y = Y2(p)
            % [Y_{2,-2}; ...; Y_{2,2}] at unit vector p
            x = p(1); y = p(2); z = p(3);
            Y = [sqrt(15/(4*pi))*x*y;
                 sqrt(15/(4*pi))*y*z;
                 sqrt(5/(16*pi))*(3*z^2 - 1);
                 sqrt(15/(4*pi))*x*z;
                 sqrt(15/(16*pi))*(x^2 - y^2)];
        end
    end
end