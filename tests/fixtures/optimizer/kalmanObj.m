function [f, g] = kalmanObj(x, K, ~, ~)
% Synthetic objective on the actual model struct used by the optimizer.
    [f, g] = K.testObjective(x);
end
