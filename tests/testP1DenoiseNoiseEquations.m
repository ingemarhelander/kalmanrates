classdef testP1DenoiseNoiseEquations < matlab.unittest.TestCase
    % Independent projection (18), fitting (19-20), and noise (43) oracles.
    % Unit measurement-noise penalties match denoise's current convention.
    % Source (96)-(97) has an observation-sign discrepancy; see TEST_STATUS.
    properties (TestParameter)
        method = struct('fixedPoint',0,'direct',1)
        objective = struct('quadratic',1,'cubic',2,'sine',3)
        weighting = struct('equal',[1 1 1],'unequal',[9 .25 .7])
        embedding = struct('xy',0,'tilted',1)
    end
    properties
        ModelFunction
    end
    methods (TestClassSetup)
        function exposeUnmodifiedLocalFittingFunctions(testCase)
            % Do not change production visibility or copy a solver into tests.
            % Load its complete local-function tail in a disposable namespace.
            root = fileparts(fileparts(mfilename('fullpath')));
            source = fileread(fullfile(root,'scripts','functions','denoise.m'));
            marker = 'function [Q, q, c, e, ok] = get_quadratic_approx_in_subspace(';
            first = strfind(source,marker);
            testCase.assertNumElements(first,1);
            tail = source(first:end);
            tail = strrep(tail,marker, ...
                'function [Q, q, c, e, ok] = p1NoiseModel(');
            folder = tempname; mkdir(folder);
            testCase.addTeardown(@() rmdir(folder,'s'));
            file = fullfile(folder,'p1NoiseModel.m');
            fid = fopen(file,'w');
            testCase.assertGreaterThanOrEqual(fid,0);
            fwrite(fid,tail,'char'); fclose(fid);
            oldPath = path;
            testCase.addTeardown(@() path(oldPath));
            addpath(folder);
            testCase.ModelFunction = str2func('p1NoiseModel');
        end
    end
    methods (Test)
        function knownNoiseIsReducedInValuesAndGradients(testCase,method,objective)
            [X,F,G,trueF,trueG] = existingCloud(objective);
            verifyNoiseReduction(testCase,X,F,G,trueF,trueG,method, ...
                sprintf('injected-%d',objective));
        end
        function singlePrecisionNoiseIsReducedForQuadratic(testCase,method)
            [X,~,~,trueF,trueG] = existingCloud(1);
            % Actual finite-precision arithmetic, not injected random noise.
            % Restrict to a quadratic to isolate roundoff from Taylor bias.
            xs = single(X); H = single([2 .3;.3 1.4]); b = single([.8;.6]);
            F = double(single(.5)*sum(xs.*(H*xs),1)+b'*xs);
            G = double(H*xs+b);
            verifyNoiseReduction(testCase,X,F,G,trueF,trueG,method,'single-quadratic');
        end
        function exactAmbientQuadraticProjectsAndLifts(testCase,method,embedding)
            [B,normal] = embeddingBasis(embedding);
            [Z,~,~] = existingCloud(1);
            X = B*Z+.7*normal;
            H = [2 .3 .4;.3 1.4 -.2;.4 -.2 3]; linear = [.8;.6;.2];
            F = .5*sum(X.*(H*X),1)+linear'*X;
            G = H*X+linear;
            [Q,q,c,e,ok] = testCase.ModelFunction(X,F,G,B,method, ...
                struct('w_xi',1,'wbar_xi',1),false,0,1);
            testCase.assertTrue(ok);
            % Analytic restriction of an ambient quadratic to an affine
            % plane. P is built from its known normal, independently of B.
            P = eye(3)-normal*normal';
            x = X(:,end);
            errors = [norm(Q-P*H*P,'fro'),norm(q-P*(H*x+linear)), ...
                abs(c-(.5*x'*H*x+linear'*x)),norm(e,'fro')];
            fprintf('REQ18 analytic method=%d embedding=%d maxError=%.3e\n', ...
                method,embedding,max(errors));
            testCase.verifyLessThanOrEqual(max(errors),2e-9);
            % Reconstructed values and projected gradients at every sample
            % check the coordinate conversion and the lift together.
            D = X-x;
            testCase.verifyEqual(.5*sum(D.*(Q*D),1)+q'*D+c,F,'AbsTol',2e-9);
            testCase.verifyEqual(Q*D+q,P*G,'AbsTol',2e-9);
        end
        function noisyModelIsInvariantUnderBasisChanges(testCase,method,embedding)
            [B,normal] = embeddingBasis(embedding);
            [Z,F,Gsmall] = existingCloud(2);
            X = B*Z; G = B*Gsmall+normal*cos(1:size(Z,2));
            [Q,q,c,e,ok] = testCase.ModelFunction(X,F,G,B,method, ...
                struct('w_xi',1,'wbar_xi',1),false,0,1);
            testCase.assertTrue(ok);
            angle = .37;
            changes = {[cos(angle) -sin(angle);sin(angle) cos(angle)], ...
                [-1 0;0 1],[0 1;1 0]};
            for k=1:numel(changes)
                [Qr,qr,cr,er,ok] = testCase.ModelFunction(X,F,G,B*changes{k}, ...
                    method,struct('w_xi',1,'wbar_xi',1),false,0,1);
                testCase.assertTrue(ok);
                error = norm([Qr(:)-Q(:);qr-q;cr-c;er(:)-e(:)],inf);
                fprintf('REQ18 basis method=%d embedding=%d change=%d error=%.3e\n', ...
                    method,embedding,k,error);
                testCase.verifyLessThanOrEqual(error,2e-9);
            end
        end
        function normalComponentsDoNotChangeProjectedModel(testCase,method,embedding)
            [B,normal] = embeddingBasis(embedding);
            [Z,F,Gsmall] = existingCloud(3);
            X = B*Z; G = B*Gsmall; index = 1:size(Z,2);
            [Q,q,c,e,ok] = testCase.ModelFunction(X,F,G,B,method, ...
                struct('w_xi',1,'wbar_xi',1),false,0,1);
            testCase.assertTrue(ok);
            [Qn,qn,cn,en,ok] = testCase.ModelFunction( ...
                X+normal*(3*sin(index)),F,G+normal*(2*cos(index)),B,method, ...
                struct('w_xi',1,'wbar_xi',1),false,0,1);
            testCase.assertTrue(ok);
            error = norm([Qn(:)-Q(:);qn-q;cn-c;en(:)-e(:)],inf);
            membership = max([norm(normal'*Qn),abs(normal'*qn), ...
                norm(normal'*en(2:end,:))]);
            fprintf('REQ18 normal method=%d embedding=%d error=%.3e membership=%.3e\n', ...
                method,embedding,error,membership);
            testCase.verifyLessThanOrEqual(error,2e-9);
            testCase.verifyLessThanOrEqual(membership,1e-12);
        end
        function poorlySpreadExistingCaseSatisfiesStationarity(testCase,method)
            % Existing testIllConditionedModelContinuesWithOrWithoutSpreadCheck
            % checks a warning/finite direction, but not equation residuals.
            X = [-2 -1 0 1 2; .3*[-2 -1 0 1 2]+1e-7*[0 1 -1 1 0]];
            F = -(X(1,:)-1).^2-X(2,:).^2;
            G = [-2*(X(1,:)-1);-2*X(2,:)];
            [Q,q,c,e,ok] = testCase.ModelFunction(X,F,G,eye(2),method, ...
                struct('w_xi',1,'wbar_xi',1),false,0,1);
            testCase.assertTrue(ok);
            [H,observed,w] = independentDesign(X,F,G,[1 1 1]);
            y = [Q(1,1);Q(2,1);Q(2,2);q;c];
            noise = [e(1,:)';reshape(e(2:end,:),[],1)];
            misfit = H*y+noise-observed;
            residual = norm([H'*(w.*misfit);w.*misfit+noise],inf) / ...
                max(1,norm([H'*(w.*observed);w.*observed],inf));
            fprintf('P1 poorly-spread method=%d residual=%.3e\n',method,residual);
            testCase.verifyLessThanOrEqual(residual,2e-10);
        end
        function fittedModelAndNoiseMatchJointObjective(testCase,method,objective,weighting)
            [X,F,G] = existingCloud(objective);
            weights = struct('w_xi',weighting(1),'wbar_xi',weighting(2));
            [Q,q,c,e,ok] = testCase.ModelFunction(X,F,G,eye(2), ...
                method,weights,false,0,weighting(3));
            testCase.assertTrue(ok);
            [H,observed,w] = independentDesign(X,F,G,weighting);
            % Solve min ||sqrt(W)*(observed-H*y-noise)||^2 + ||noise||^2
            % jointly by rectangular least squares: no Schur complement,
            % production scaling, duplication matrix or fixed-point updates.
            count = numel(observed); parameters = size(H,2);
            S = diag(sqrt(w));
            joint = [S*H S; zeros(count,parameters) eye(count)];
            oracle = joint \ [S*observed;zeros(count,1)];
            y = [Q(1,1);Q(2,1);Q(2,2);q;c];
            noise = [e(1,:)';reshape(e(2:end,:),[],1)];
            misfit = H*y + noise - observed;
            modelResidual = H'*(w.*misfit);
            noiseResidual = w.*misfit + noise;
            residual = norm([modelResidual;noiseResidual],inf) / ...
                max(1,norm(joint'*[S*observed;zeros(count,1)],inf));
            relativeError = norm([y;noise]-oracle,inf)/max(1,norm(oracle,inf));
            fprintf('P1 noise method=%d objective=%d weights=%g/%g scale=%g residual=%.3e oracle=%.3e\n', ...
                method,objective,weighting,residual,relativeError);
            testCase.verifyLessThanOrEqual(residual,2e-10);
            testCase.verifyLessThanOrEqual(relativeError,2e-9);
            testCase.verifyGreaterThan(norm(noise),1e-4);
        end
    end
end

function verifyNoiseReduction(t,X,F,G,trueF,trueG,method,label)
    [Q,q,c,e,ok] = t.ModelFunction(X,F,G,eye(2),method, ...
        struct('w_xi',1,'wbar_xi',1),false,0,1);
    t.assertTrue(ok);
    correctedF = F-e(1,:); correctedG = G-e(2:end,:);
    D = X-X(:,end);
    fittedF = .5*sum(D.*(Q*D),1)+q'*D+c;
    fittedG = Q*D+q;
    rawF = norm(F-trueF,'fro')/sqrt(numel(F));
    rawG = norm(G-trueG,'fro')/sqrt(numel(G));
    t.assertGreaterThan(rawF,0); t.assertGreaterThan(rawG,0);
    errors = [norm(correctedF-trueF,'fro')/sqrt(numel(F)), ...
        norm(correctedG-trueG,'fro')/sqrt(numel(G)), ...
        norm(fittedF-trueF,'fro')/sqrt(numel(F)), ...
        norm(fittedG-trueG,'fro')/sqrt(numel(G))];
    ratios = errors./[rawF rawG rawF rawG];
    fprintf(['REQ43 method=%d case=%s rawF=%.12g rawG=%.12g ' ...
        'correctedF=%.12g correctedG=%.12g fittedF=%.12g fittedG=%.12g\n'], ...
        method,label,rawF,rawG,errors);
    fprintf('REQ43 ratios method=%d case=%s correctedF=%.12g correctedG=%.12g fittedF=%.12g fittedG=%.12g\n', ...
        method,label,ratios);
    % Acceptance was fixed before running: each f/g RMSE must decrease.
    % No blended score can hide deterioration of either quantity.
    t.verifyLessThan(ratios,ones(1,4));
end

function [B,normal] = embeddingBasis(which)
    if which==0
        B = [1 0;0 1;0 0]; normal = [0;0;1];
    else
        B = [1/sqrt(2) -1/sqrt(6);1/sqrt(2) 1/sqrt(6);0 2/sqrt(6)];
        normal = [1;-1;1]/sqrt(3);
    end
end

function [H,observed,w] = independentDesign(X,F,G,weighting)
    D = X-X(:,end); m = size(X,2);
    Hf = [.5*D(1,:)'.^2 D(1,:)'.*D(2,:)' .5*D(2,:)'.^2 ...
        D' ones(m,1)];
    Hg = zeros(2*m,6);
    for i=1:m
        a = D(1,i); b = D(2,i);
        Hg(2*i-1:2*i,:) = [a b 0 1 0 0;0 a b 0 1 0];
    end
    distances = vecnorm(D);
    distanceWeight = exp(-.5*(distances/mean(distances)/weighting(3)).^2);
    H = [Hf;Hg]; observed = [F';G(:)];
    w = [weighting(1)*distanceWeight'; ...
        repelem(weighting(2)*distanceWeight',2)];
end

function [X,F,G,trueF,trueG] = existingCloud(which)
    % Same objectives, seeds and cloud construction as Ida's existing
    % checkDenoising helper; no parameter study or random acceptance rule.
    oldRng = rng; restore = onCleanup(@() rng(oldRng)); %#ok<NASGU>
    rng(11*which,'twister');
    center = [.35;-.2];
    X = [center+.12*randn(2,30),center];
    H = [2 .3;.3 1.4]; b = [.8;.6];
    F = .5*sum(X.*(H*X),1)+b'*X; G = H*X+b;
    if which==2
        F = F+.1*(X(1,:).^3-.5*X(2,:).^3);
        G = G+[.3*X(1,:).^2;-.15*X(2,:).^2];
    elseif which==3
        F = F+.15*sin(X(1,:))+.1*cos(X(2,:));
        G = G+[.15*cos(X(1,:));-.1*sin(X(2,:))];
    end
    trueF = F; trueG = G;
    truth = G(:,end); perpendicular = [-truth(2);truth(1)];
    functionNoise = .01*randn(size(F));
    gradientNoise = .08*randn(size(G));
    gradientNoise(:,end) = .6*norm(truth)*perpendicular/norm(perpendicular);
    F = F+functionNoise; G = G+gradientNoise;
end
