classdef testP1LineSearchStopping < matlab.unittest.TestCase
    % Req 54 only specifies a stop criterion. These tests pin the current
    % slope, proximity and evaluation-budget rules, not an obsolete design.
    methods (TestClassSetup)
        function paths(t)
            root = fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'scripts','line_search')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','stubs')));
        end
    end
    methods (Test)
        function evaluationBudgetTerminatesBeforeFit(t)
            K = @(x) deal(x,1);
            [a,x,f,g,e] = line_search_main(0,0,1,1,K,0,1, ...
                struct('alphaMin',1,'maxEvals',1));
            t.verifyNumElements(e.F,2);
            t.verifyEqual([a x f g],[1 1 1 1]);
            t.verifyEmpty(e.fit);
            t.verifyNotEmpty(e.reason);
        end
        function zeroSlopeAtImprovedPointStops(t)
            K = @(x) deal(-(x-0.5)^2,1-2*x);
            [a,x,f,g,e] = line_search_main(0,-0.25,1,1,K,0,1, ...
                struct('alphaMin',1,'maxEvals',10,'c',0.01));
            t.verifyEqual([a x f g],[0.5 0.5 0 0],'AbsTol',1e-12);
            t.verifyNumElements(e.A,5);
            t.verifySubstring(e.reason,'lutningen');
        end
        function proximityStopsWithNonzeroSlope(t)
            K = @(x) deal(x,1);
            [a,~,f,g,e] = line_search_main(0,0,1,1,K,0,1, ...
                struct('alphaMin',1,'maxEvals',10,'c',0,'dMin',2));
            t.verifyEqual([a f g],[1 1 1]);
            t.verifyNumElements(e.A,5);
            t.verifySubstring(e.reason,'redan utvärderad');
        end
    end
end
