function [f,g] = kalmanObj(x,K,mu,~)
% Stateful additive test likelihood; no production Kalman/MEX code.
    z = cell2mat(K.z(:));
    past = [0; cumsum(z(1:end-1))];
    f = sum(x(1)*z+past)+mu*1e6;
    g = sum(z);
end
