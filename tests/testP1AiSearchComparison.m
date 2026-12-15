classdef testP1AiSearchComparison < matlab.unittest.TestCase
    % Req 48: compare the production CG subsystem with the independent
    % SVD/null-space implementation already identified as AI code in Git.
    % Equal results are required only where the algorithms promise the
    % same operation. Different span-fallback policies are compared openly.
    properties (TestParameter)
        scenario = {'initial','history','dependentHistory','lowerBound'};
    end
    methods (TestClassSetup)
        function paths(t)
            root = fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'scripts','functions')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'AI_Implementations')));
        end
    end
    methods (Test)
        function commonProjectionAndBoundCasesAgree(t,scenario)
            x = zeros(3,1); g = [2;3;4]; lower = -inf(3,1); D = zeros(3,0);
            switch scenario
                case 'history', D = [1;0;0];
                case 'dependentHistory', D = [1 0 1;0 1 1;1 1 2];
                case 'lowerBound', x = [0.1;2;3]; g = [-2;1;3]; lower(1) = 0;
            end
            [original,Do] = find_search_direction(x,g,lower,D);
            [reference,Dr] = find_search_direction_orthogonal(x,g,lower,D);
            t.verifyEqual(original,reference,'AbsTol',1e-12);
            t.verifyEqual(Do,Dr);
            for entry = {original,reference}
                direction = entry{1};
                t.verifyTrue(all(isfinite(direction)));
                t.verifyGreaterThan(g'*direction,0);
                t.verifyGreaterThanOrEqual(x+direction,lower);
                t.verifyLessThanOrEqual(norm(D'*direction),1e-12);
            end
            % Compare actual objective gains on the same known concave
            % quadratic with gradient g at x, beyond direction equality.
            gainOriginal = g'*original-0.5*(original'*original);
            gainReference = g'*reference-0.5*(reference'*reference);
            t.verifyGreaterThan(gainOriginal,0);
            t.verifyEqual(gainOriginal,gainReference,'AbsTol',1e-12);
            fprintf('AI COMPARISON %s: directionDifference=%.3g gainOriginal=%.12g gainAI=%.12g\n', ...
                scenario,norm(original-reference),gainOriginal,gainReference);
        end
        function differentSpanFallbackPoliciesRemainVisible(t)
            x = zeros(3,1); g = [3;4;0]; lower = -inf(3,1);
            D = [1 0;0 1;0 0];
            [original,Do] = find_search_direction(x,g,lower,D);
            [reference,Dr] = find_search_direction_orthogonal(x,g,lower,D);
            % Production prunes the less aligned direction; AI resets all
            % history. This expected design difference is not a code defect.
            t.verifyEqual(Do,[0;1;0]);
            t.verifyEqual(original,[1;0;0],'AbsTol',1e-12);
            t.verifyEmpty(Dr);
            t.verifyEqual(reference,[0.6;0.8;0],'AbsTol',1e-12);
            t.verifyGreaterThan(g'*original,0);
            t.verifyGreaterThan(g'*reference,0);
            fprintf('AI COMPARISON span fallback: retainedOriginal=%d retainedAI=%d directionDifference=%.12g\n', ...
                size(Do,2),size(Dr,2),norm(original-reference));
        end
    end
end
