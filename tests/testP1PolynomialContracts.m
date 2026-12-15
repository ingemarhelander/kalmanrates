classdef testP1PolynomialContracts < matlab.unittest.TestCase
    % Independent acceptance oracles for requirements 22, 23, 24 and 26.
    properties (TestParameter)
        scale = {1, 1e-6, 100};
        method = {'grid', 'newton'};
    end
    methods (TestClassSetup)
        function paths(t)
            root = fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'scripts','line_search')));
        end
    end
    methods (Test)
        function exactCubicInPhysicalCoordinates(t, scale)
            a = scale*linspace(0,1,11)';
            z = a/scale;
            F = 2+3*z-4*z.^2+0.5*z.^3;
            S = (3-8*z+1.5*z.^2)/scale;
            fit = poly_fit_ml(a,F,S,3);
            t.verifyTrue(fit.converged);
            t.verifyEqual(fit.y.*scale.^(0:3)',[2;3;-4;0.5],'AbsTol',1e-9);
            t.verifyEqual(fit.rF,F-polyval(flipud(fit.y),a),'AbsTol',1e-12);
            t.verifyEqual(fit.rG,S-polyval(polyder(flipud(fit.y)),a),'AbsTol',1e-8/scale);
        end
        function residualsAndWeightsObeyIndependentNormalEquations(t, scale)
            z = linspace(0,1,17)'; a = scale*z;
            F = 2+3*z-4*z.^2+0.02*sin(17*z);
            S = (3-8*z+0.15*cos(23*z))/scale;
            fit = poly_fit_ml(a,F,S,2);
            A = [ones(size(z)), z, z.^2];
            B = [zeros(size(z)), ones(size(z)), 2*z];
            % Solve the final weighted least-squares system independently
            % in dimensionless coordinates, without production evaluators.
            wS = fit.wG/scale^2;
            expected = [sqrt(fit.wF)*A; sqrt(wS)*B] \ ...
                [sqrt(fit.wF)*F; sqrt(wS)*S*scale];
            t.verifyTrue(fit.converged);
            t.verifyEqual(fit.y.*scale.^(0:2)',expected,'AbsTol',1e-7);
            t.verifyEqual(fit.rF,F-A*(fit.y.*scale.^(0:2)'),'AbsTol',1e-12);
            t.verifyEqual(fit.rG,S-B*(fit.y.*scale.^(0:2)')/scale,'AbsTol',1e-9/scale);
            t.verifyEqual(fit.sigmaF^2,mean(fit.rF.^2),'RelTol',1e-10);
            t.verifyEqual(fit.sigmaG^2,mean(fit.rG.^2),'RelTol',1e-10);
            t.verifyEqual(fit.wF*fit.sigmaF^2,1,'AbsTol',1e-12);
            t.verifyEqual(fit.wG*fit.sigmaG^2,1,'AbsTol',1e-12);
        end
        function repeatedLocationsRejectUnidentifiableQuadratic(t)
            t.verifyError(@() poly_fit_ml([0;0],[1;1],[2;2],2),'poly_fit_ml:rankDeficient');
        end
        function firstPointUsesPredictedIncreaseAndClamps(t)
            t.verifyEqual(initial_step_length_main([200;0],[1;7],1e-5),0.5);
            t.verifyEqual(initial_step_length_main(2,1,1e-5),1);
            t.verifyEqual(initial_step_length_main(0,1,1e-5),1);
            t.verifyEqual(initial_step_length_main(1e9,1,1e-5),1e-5);
        end
        function findsFirstLocalMaximumEvenWhenEndpointIsHigher(t, method)
            % Req 24, clarified by the user: seek the first local maximum.
            % The requirement PDF does not require the global maximum.
            % p'= (a-.2)(a-.5): maximum at .2, minimum at .5.
            fit.y = [0;0.1;-0.35;1/3];
            if strcmp(method,'grid')
                a = find_step_length(fit,1e-3,1);
            else
                a = find_step_length_newton(fit,1000,1,1e-3);
            end
            tolerance = 1e-12;
            if strcmp(method,'grid'), tolerance = 0.5e-3+1e-12; end
            t.verifyEqual(a,0.2,'AbsTol',tolerance);
            t.verifyLessThan(polyval(polyder(polyder(flipud(fit.y))),a),0);
            t.verifyGreaterThan(polyval(flipud(fit.y),1),polyval(flipud(fit.y),a));
        end
        function twoStartingPointsIdentifyQuadratic(t)
            a = [0; initial_step_length_main(200,1,1e-10)];
            F = 1+200*a-30*a.^2; S = 200-60*a;
            t.verifyEqual(a,[0;0.5]);
            fit = poly_fit_ml(a,F,S,2);
            t.verifyTrue(fit.converged);
            t.verifyEqual(fit.y,[1;200;-30],'AbsTol',1e-8);
        end
        function insufficientPointsKeepDegreeTwo(t)
            for m = 2:4
                a = linspace(0,1,m)';
                % A cubic requests more complexity than the point budget
                % permits; it must still return the degree-two fallback.
                F = 1+2*a-3*a.^3; S = 2-9*a.^2;
                [q,fit,info] = select_poly_degree(a,F,S);
                t.verifyEqual(q,2,sprintf('m=%d',m));
                t.verifyEqual(info.qMax,2);
                t.verifyNumElements(fit.y,3);
                t.verifyTrue(all(isfinite(fit.y)));
                t.verifyEmpty(info.LR);
            end
        end
        function localMaximumWinsOverLaterHigherLocalMaximum(t, method)
            % Independent polynomial with two local maxima; the first is
            % the intended answer even though the second is higher.
            polynomial = polyint(-poly([0.2 0.3 0.8]));
            fit.y = flipud(polynomial(:));
            if strcmp(method,'grid')
                a = find_step_length(fit,1e-3,1);
                tolerance = 0.5e-3+1e-12;
            else
                a = find_step_length_newton(fit,1000,1,1e-3);
                tolerance = 1e-12;
            end
            t.verifyEqual(a,0.2,'AbsTol',tolerance);
            t.verifyGreaterThan(polyval(polynomial,0.8),polyval(polynomial,0.2));
        end
    end
end
