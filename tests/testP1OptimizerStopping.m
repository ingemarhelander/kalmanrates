classdef testP1OptimizerStopping < matlab.unittest.TestCase
    % Req 3/34: exercise the real outer loop and persisted history.
    properties
        Sandbox
    end
    methods (TestMethodSetup)
        function sandbox(t)
            root = fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers')));
            t.Sandbox = OptimizerSandbox(t);
            t.Sandbox.configure(struct('numStarts',1,'parallel',0));
        end
    end
    methods (Test)
        function iterationBudgetStopsNonconvergedObjective(t)
            [saved,log] = t.Sandbox.run(struct('maxIter',3));
            t.verifyEqual(saved.runs.iterations,3);
            t.verifyNumElements(saved.runs.stepSizes,3);
            t.verifySize(saved.runs.xs,[5 4]);
            t.verifyEqual(saved.runs.xs(1,:),0.4+(0:3),'AbsTol',1e-12);
            t.verifySubstring(log,'Maximum number of iterations');
        end
        function smallGradientStopsBeforeIterationBudget(t)
            s = t.Sandbox;
            s.setObjective(@(x) deal(1e-9*x(1),[1e-9;zeros(numel(x)-1,1)]));
            [saved,log] = s.run(struct('maxIter',10));
            t.verifyEqual(saved.runs.iterations,1);
            t.verifyLessThan(norm(saved.runs.g),1e-7);
            t.verifySubstring(log,'The norm of the gradient');
        end
        function threeUnchangedIteratesStopAndRetainBest(t)
            s = t.Sandbox; base = s.basePoint();
            s.setObjective(@(x) finiteOnlyAtBase(x,base));
            [saved,log] = s.run(struct('maxIter',10));
            t.verifyEqual(saved.runs.iterations,3);
            t.verifyEqual(saved.runs.xs,repmat(base,1,4));
            t.verifyEqual(saved.runs.f,base(1));
            t.verifySubstring(log,'x has not changed in 3 consecutive iterations');
        end
    end
end

function [f,g] = finiteOnlyAtBase(x,base)
    f = x(1); g = [1;zeros(numel(x)-1,1)];
    if ~isequal(x,base), f = NaN; end
end
