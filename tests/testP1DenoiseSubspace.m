classdef testP1DenoiseSubspace < matlab.unittest.TestCase
    % Req 21: the final direction must belong to span(B), including after
    % ascent correction. Extends the existing full-space angle scenarios
    % to a proper two-dimensional subspace of three-dimensional space.
    % Does not duplicate Ida's parameter/noise/spread studies.
    properties (TestParameter)
        method = struct('fixedPoint',0,'direct',1);
        basis = {'xy','xz','tilted'};
        correction = {'default','configured'};
    end
    methods (TestClassSetup)
        function paths(t)
            root = fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'scripts','functions')));
        end
    end
    methods (Test)
        function consistentGradientPreservesSubspace(t,method,basis)
            [x,g,B,evals] = scenario(basis,false);
            d = denoise(x,0,g,B,{evals},2,[],[],[],-inf(3,1), ...
                struct('fixed_or_exact',method),weights());
            t.assertTrue(all(isfinite(d)));
            t.assertGreaterThan(norm(d),0);
            t.verifyLessThanOrEqual(norm(d-B*(B'*d))/norm(d),1e-12);
            t.verifyGreaterThan(g'*d,0);
        end
        function correctionKeepsFullGradientAngleWhenAttainable(t,method,basis)
            [x,g,B,evals] = scenario(basis,true);
            target = 0.1;
            d = denoise(x,0,g,B,{evals},2,[],[],[],-inf(3,1), ...
                struct('fixed_or_exact',method,'denoise_min_cos_angle',target),weights());
            t.verifyLessThanOrEqual(norm(d-B*(B'*d)),1e-12);
            t.verifyEqual(g'*d/(norm(g)*norm(d)),target,'AbsTol',1e-12);
        end
        function unattainableAngleUsesBestSubspaceAscent(t,method,basis)
            [x,g,B,evals] = scenario(basis,true);
            projected = B*(B'*g);
            target = 0.99;
            t.assertLessThan(norm(projected)/norm(g),target);
            d = denoise(x,0,g,B,{evals},2,[],[],[],-inf(3,1), ...
                struct('fixed_or_exact',method,'denoise_min_cos_angle',target),weights());
            t.verifyEqual(d,projected/norm(projected),'AbsTol',1e-12);
            t.verifyGreaterThan(g'*d,0);
        end
        function normalGradientReturnsNoDirection(t,method,basis)
            [x,~,B,evals] = scenario(basis,false);
            normal = null(B');g = normal(:,1);
            d = denoise(x,0,g,B,{evals},2,[],[],[],-inf(3,1), ...
                struct('fixed_or_exact',method),weights());
            t.verifyEqual(d,zeros(size(x)),'AbsTol',1e-12);
        end
        function correctionStillRespectsLowerBounds(t,method,basis)
            [x,g,B,evals] = scenario(basis,true);
            xLbd = -0.02*ones(size(x));
            d = denoise(x,0,g,B,{evals},2,[],[],[],xLbd, ...
                struct('fixed_or_exact',method),weights());
            t.verifyGreaterThan(norm(d),0);
            t.verifyLessThanOrEqual(norm(d-B*(B'*d)),1e-12);
            t.verifyGreaterThan(g'*d,0);
            t.verifyGreaterThanOrEqual(x+d,xLbd);
        end
        function ascentCorrectionMustNotLeaveSubspace(t,method,basis,correction)
            [x,g,B,evals] = scenario(basis,true);
            config = struct('fixed_or_exact',method);
            if strcmp(correction,'configured'), config.denoise_min_cos_angle=0.1; end
            % Control uses identical inputs and fit with only the ascent
            % correction disabled. It isolates the transformation under test.
            noCorrection = config; noCorrection.denoise_min_cos_angle=-1;
            before = denoise(x,0,g,B,{evals},2,[],[],[],-inf(3,1),noCorrection,weights());
            t.assertGreaterThan(norm(before),0);
            t.assertLessThanOrEqual(norm(before-B*(B'*before))/norm(before),1e-12);
            t.assertLessThan(g'*before,0,'Fixture must require ascent correction.');
            % A feasible ascent direction exists within span(B), so the
            % membership assertion is not incompatible with the ascent rule.
            feasible = B*(B'*g); feasible = feasible/norm(feasible);
            t.assertGreaterThan(g'*feasible/norm(g),0.1);
            d = denoise(x,0,g,B,{evals},2,[],[],[],-inf(3,1),config,weights());
            t.assertTrue(all(isfinite(d)));
            t.assertGreaterThan(norm(d),0);
            residual = norm(d-B*(B'*d))/norm(d);
            fprintf('REQ21 method=%d basis=%s correction=%s residualBefore=%.12g residualAfter=%.12g cos=%.12g\n', ...
                method,basis,correction,norm(before-B*(B'*before))/norm(before),residual,g'*d/(norm(g)*norm(d)));
            t.verifyGreaterThan(g'*d,0);
            t.verifyLessThanOrEqual(residual,1e-12, ...
                'Req 21: the returned direction must remain inside span(B).');
        end
    end
end
function [x,g,B,evals] = scenario(basis,noisy)
    R=eye(3);
    if strcmp(basis,'xz'), R=R(:,[1 3 2]); end
    if strcmp(basis,'tilted')
        R=[1 0 -1;0 sqrt(2) 0;1 0 1]/sqrt(2);
    end
    B=R(:,1:2); x=zeros(3,1);
    Z=[0 1 -1 0 0 0.5 -0.5; 0 0 0 1 -1 0.5 -0.5];
    % f(z)=.5*(z1^2+z2^2)+z1+z3, on z3=0.
    F=0.5*sum(Z.^2,1)+Z(1,:);
    G=R*[Z(1,:)+1; Z(2,:); ones(1,size(Z,2))];
    evals=struct('X',B*Z,'F',F,'G',G);
    g=R*[1;0;1];
    if noisy, g=R*[-1;0.5;1]; end
end
function w = weights()
    w=struct('w_xi',1,'wbar_xi',1);
end
