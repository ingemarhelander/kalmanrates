classdef testP1ParallelFailures < matlab.unittest.TestCase
    % Req 44/54 regression: speculative evaluation must retain serial errors
    % and invalid-point handling. Uses the documented struct KPool seam.
    methods (TestClassSetup)
        function paths(t)
            root = fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'scripts','line_search')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','stubs')));
        end
    end
    methods (Test)
        function failedBatchPointDoesNotLoseOtherResults(t)
            K = @throwsAtOne;
            [F,G,failed] = evaluate_points(0,1,[0.25 1 0.5],0,1,struct('Value',K));
            t.verifyEqual(failed,[false true false]);
            t.verifyEqual(F([1 3]),[0.25 0.5]);
            t.verifyEqual(G([1 3]),[1 1]);
            t.verifyTrue(isnan(F(2)) && isnan(G(2)));
        end
        function neededWorkerErrorIsRethrownSerially(t)
            opts = struct('alphaMin',1,'maxEvals',4,'KPool',struct('Value',@throwsAtOne));
            t.verifyError(@() line_search_main(0,0,1,1,@throwsAtOne,0,1,opts), ...
                'p1:ObjectiveFailure');
        end
        function invalidPointsPreserveSerialTrajectory(t)
            K = @invalidBeyondHalf;
            opts = struct('alphaMin',1,'maxEvals',7);
            [a,x,f,g,e] = line_search_main(0,0,1,1,K,0,1,opts);
            opts.KPool = struct('Value',K);
            [ap,xp,fp,gp,ep] = line_search_main(0,0,1,1,K,0,1,opts);
            t.verifyEqual([ap xp fp gp],[a x f g]);
            t.verifyEqual(ep.A,e.A);
            t.verifyEqual(ep.F,e.F);
            t.verifyEqual(ep.G,e.G);
            t.verifyEqual(ep.reason,e.reason);
            t.verifyLessThanOrEqual(max(ep.A),0.5);
            t.verifyTrue(all(isfinite(ep.F)) && all(isfinite(ep.G)));
        end
    end
end

function [f,g] = throwsAtOne(x)
    if x == 1, error('p1:ObjectiveFailure','Deliberate deterministic failure'); end
    f = x; g = 1;
end
function [f,g] = invalidBeyondHalf(x)
    f = x-x^2; g = 1-2*x;
    if x > 0.5, f = NaN; g = Inf; end
end
