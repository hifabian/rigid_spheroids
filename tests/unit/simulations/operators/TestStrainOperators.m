classdef TestStrainOperators < matlab.unittest.TestCase
% Tests for strain_operators.m. S{m+3} = S^{(2,m)}, m = -2..2.
    properties
        Lmax = 24;
        S; iLx; iLy; iLz; lam; lv; mv;
    end

    methods (TestMethodSetup)
        function buildMatrices(tc)
            [~, tc.iLx, tc.iLy, tc.iLz] = angular_momentum(tc.Lmax);
            tc.S = strain_operators(tc.Lmax, tc.iLx, tc.iLy, tc.iLz);
            N = idx(tc.Lmax, tc.Lmax, tc.Lmax);
            [tc.lv, tc.mv] = deal(zeros(N,1));
            for l = 0:2:tc.Lmax
                for m = -l:l
                    tc.lv(idx(l,m,tc.Lmax)) = l;
                    tc.mv(idx(l,m,tc.Lmax)) = m;
                end
            end
            tc.lam = tc.lv.*(tc.lv+1);
        end
    end

    methods (Access = private)
        function verifyRotated(tc, U, A, B)
            A = full(A); B = full(B);
            tc.verifyLessThan(norm(U*A*U' - B, 'fro'), 1e-12*norm(B, 'fro'));
        end
    end

    methods (Test)
        function testSize(tc)
            N = idx(tc.Lmax, tc.Lmax, tc.Lmax);
            tc.verifyLength(tc.S, 5);
            for k = 1:5
                tc.verifySize(tc.S{k}, [N N]);
            end
        end

        function testProbabilityConserved(tc)
            % Row (0,0) vanishes: d/dt b_00 = 0 for any strain
            for k = 1:5
                tc.verifyLessThan(norm(tc.S{k}(1,:), 'inf'), 1e-12);
            end
        end

        function testIsotropicResponse(tc)
            % S^{(2,m)} Y_00 = 6/sqrt(4 pi) Y_{2,m}: first-order alignment
            % of the isotropic state, psi_1 = (beta/Dr) phi psi_0
            N = idx(tc.Lmax, tc.Lmax, tc.Lmax);
            e00 = sparse(1, 1, 1, N, 1);
            for m = -2:2
                e2m = sparse(idx(2,m,tc.Lmax), 1, 1, N, 1);
                tc.verifyEqual(full(tc.S{m+3}*e00), ...
                    full(6/sqrt(4*pi)*e2m), 'AbsTol', 1e-12);
            end
        end

        function testClosedFormValues(tc)
            % S^{(2,0)} between (2,0) and (4,0):
            % T = int Y20 Y20 Y40 = 3/(7 sqrt(pi)),
            % factors 2(l+3) = 10 (up) and -2l = -4 (down) for l = 2
            L = tc.Lmax; S20 = tc.S{3};
            a = idx(2,0,L); b = idx(4,0,L);
            tc.verifyEqual(full(S20(b,a)),  30/(7*sqrt(pi)), 'RelTol', 1e-12);
            tc.verifyEqual(full(S20(a,b)), -12/(7*sqrt(pi)), 'RelTol', 1e-12);
        end

        function testStructureST(tc)
            % S = [Lambda,T]/2 + 3T with T symmetric  <=>
            % S - S' = [Lambda, (S + S')/6]
            Lam = spdiags(tc.lam, 0, numel(tc.lam), numel(tc.lam));
            for k = 1:5
                Sk = tc.S{k}; T = (Sk + Sk')/6;
                R = (Sk - Sk') - (Lam*T - T*Lam);
                tc.verifyLessThan(norm(R, 'fro'), 1e-10*norm(Sk, 'fro'));
            end
        end

        function testRotationCovariance(tc)
            % [iL_k, S^{(2,m)}] = sum_m' (iL_k)_{(2,m'),(2,m)} S^{(2,m')}
            % for all k and m: the five S^{(2,m)} transform like Y_{2,m}.
            % Covers the four construction rules plus 11 independent ones.
            L = tc.Lmax; blk = arrayfun(@(m) idx(2,m,L), -2:2);
            iL = {tc.iLx, tc.iLy, tc.iLz};
            for k = 1:3
                Rk = full(iL{k}(blk,blk));
                for m = 1:5
                    lhs = iL{k}*tc.S{m} - tc.S{m}*iL{k};
                    rhs = sparse(size(lhs,1), size(lhs,2));
                    for mp = 1:5
                        rhs = rhs + Rk(mp,m)*tc.S{mp};
                    end
                    tc.verifyLessThan(norm(lhs - rhs, 'fro'), ...
                        1e-10*norm(tc.S{3}, 'fro'));
                end
            end
        end

        function testSelectionRules(tc)
            % Delta l in {0, +-2}; |m_a| in { ||m_b| - |mu||, |m_b| + |mu| }
            for mu = -2:2
                [a, b] = find(tc.S{mu+3});
                la = tc.lv(a); lb = tc.lv(b);
                ma = abs(tc.mv(a)); mb = abs(tc.mv(b));
                tc.verifyTrue(all(abs(la - lb) <= 2));
                tc.verifyTrue(all(ma == abs(mb - abs(mu)) ...
                                | ma == mb + abs(mu)));
            end
            % Uniaxial mode is diagonal in m (axisymmetric about z)
            [a, b] = find(tc.S{3});
            tc.verifyEqual(tc.mv(a), tc.mv(b));
        end

        function testFiniteRotationZ(tc)
            % U(alpha) = expm(-alpha iL_n) rotates a pattern by +alpha about n.
            % U(fg) = (Uf)(Ug) and [U, Lambda] = 0  =>  U S(phi) U' = S(U phi),
            % exact at any truncation (U is block-diagonal in l).
            % +45 deg about z: x^2 - y^2 -> 2xy
            U = expm(full(-pi/4*tc.iLz));
            tc.verifyRotated(U, tc.S{5}, tc.S{1});
            % +90 deg about z: x^2 - y^2 -> -(x^2 - y^2)
            U = expm(full(-pi/2*tc.iLz));
            tc.verifyRotated(U, tc.S{5}, -tc.S{5});
        end

        function testShearStrainIsPlanarExtension(tc)
            % -45 deg about y: xz -> (z^2 - x^2)/2, i.e. the extensional part
            % of xz-shear is planar extension in the xz-plane:
            %   S^{(2,1)} -> sqrt(3)/2 S^{(2,0)} - 1/2 S^{(2,2)}
            U = expm(full(pi/4*tc.iLy));
            tc.verifyRotated(U, tc.S{4}, sqrt(3)/2*tc.S{3} - 0.5*tc.S{5});
        end

        function testCyclicAxisPermutation(tc)
            % +120 deg about (1,1,1)/sqrt(3): x -> y -> z -> x, so
            % xy -> yz -> zx -> xy
            G = (tc.iLx + tc.iLy + tc.iLz)/sqrt(3);
            U = expm(full(-2*pi/3*G));
            tc.verifyRotated(U, tc.S{1}, tc.S{2});
            tc.verifyRotated(U, tc.S{2}, tc.S{4});
            tc.verifyRotated(U, tc.S{4}, tc.S{1});
        end

        function testTruncationNested(tc)
            % Leading block of a larger Lmax equals the smaller Lmax
            Ls = tc.Lmax - 6; Ns = idx(Ls, Ls, Ls);
            [~, sx, sy, sz] = angular_momentum(Ls);
            Ss = strain_operators(Ls, sx, sy, sz);
            for k = 1:5
                tc.verifyEqual(full(tc.S{k}(1:Ns,1:Ns)), full(Ss{k}), ...
                    'AbsTol', 1e-14);
            end
        end
    end
end