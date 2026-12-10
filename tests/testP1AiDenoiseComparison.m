classdef testP1AiDenoiseComparison < matlab.unittest.TestCase
    % Req 48: paired observations, objectives and errors, not assumed winners.
    % AI reference: Alva's AI-labelled commit 27524f365c84 (Huber regression).
    % Production must include main's denoise_use_newton_direction option.
    properties (TestParameter)
        method=struct('fixedPoint',0,'direct',1)
        scenario={'idaQuadratic','idaCubic','idaSine','alvaClean', ...
            'alvaOneJoint','alvaFunctionOnly','alvaGradientOnly','alvaFiveJoint'}
    end
    properties
        ProductionModel
        AiModel
        Cloud
    end
    methods (TestClassSetup)
        function fitAccessAndPaths(t)
            root=fileparts(fileparts(mfilename('fullpath')));
            oldPath=path; folder=tempname; mkdir(folder);
            t.addTeardown(@() rmdir(folder,'s'));
            t.addTeardown(@() path(oldPath));
            addpath(fullfile(root,'scripts','functions'));
            addpath(fullfile(root,'tests','fixtures','ai'));
            source=fileread(fullfile(root,'scripts','functions','denoise.m'));
            t.assertTrue(contains(source,'denoise_use_newton_direction'), ...
                'Run this comparison on latest main, which supports the matched q mode.');
            marker='function [Q, q, c, e, ok] = get_quadratic_approx_in_subspace(';
            first=strfind(source,marker); t.assertNumElements(first,1);
            writeSource(fullfile(folder,'p1ComparisonModel.m'), ...
                strrep(source(first:end),marker, ...
                'function [Q, q, c, e, ok] = p1ComparisonModel('));
            % Expose AI coefficients only in a disposable diagnostic copy.
            % IRLS iterations, scaling, weights and direction are unchanged.
            source=fileread(fullfile(root,'tests','fixtures','ai','denoise_robust.m'));
            source=strrep(source,'function d_prime = denoise_robust(', ...
                'function [d_prime, fitted] = p1AiDiagnostic(');
            marker='    gradientIndices = quadraticCount + (1:basisDimension);';
            t.assertNumElements(strfind(source,marker),1);
            source=strrep(source,marker,sprintf([ ...
                '    fitted=struct(''coefficients'',coefficients,''basis'',B);\n%s'],marker));
            writeSource(fullfile(folder,'p1AiDiagnostic.m'),source);
            source=fileread(fullfile(root,'tests','testP1DenoiseNoiseEquations.m'));
            marker='function [X,F,G,trueF,trueG] = existingCloud(which)';
            first=strfind(source,marker); t.assertNumElements(first,1);
            writeSource(fullfile(folder,'p1ComparisonCloud.m'), ...
                strrep(source(first:end),marker, ...
                'function [X,F,G,trueF,trueG] = p1ComparisonCloud(which)'));
            addpath(folder);
            t.ProductionModel=str2func('p1ComparisonModel');
            t.AiModel=str2func('p1AiDiagnostic');
            t.Cloud=str2func('p1ComparisonCloud');
        end
    end
    methods (Test)
        function matchedQModesAreComparedOnIdenticalData(t,method,scenario)
            s=makeScenario(t.Cloud,scenario);
            config=struct('fixed_or_exact',method, ...
                'denoise_use_newton_direction',false,'denoise_min_cos_angle',-1);
            weights=struct('w_xi',1,'wbar_xi',1);
            evals=struct('X',s.X,'F',s.F,'G',s.G);
            original=denoise(s.x,s.F(end),s.G(:,end),eye(2),{evals}, ...
                2,[],[],[],-inf(2,1),config,weights);
            reference=denoise_robust(s.x,s.F(end),s.G(:,end),eye(2),{evals}, ...
                2,[],[],[],-inf(2,1),config,weights);
            [Q,q,c,~,ok]=t.ProductionModel(s.X,s.F,s.G,eye(2),method, ...
                weights,true,0,1);
            t.assertTrue(ok);
            [diagnostic,fit]=t.AiModel(s.x,s.F(end),s.G(:,end),eye(2), ...
                {evals},2,[],[],[],-inf(2,1),config,weights);
            b=fit.coefficients; B=fit.basis;
            Qa=B*[b(1) b(2);b(2) b(3)]*B'; qa=B*b(4:5); ca=b(6);
            t.assertGreaterThan(norm(q),0); t.assertGreaterThan(norm(qa),0);
            t.verifyEqual(original,q/norm(q),'AbsTol',2e-9);
            t.verifyEqual(reference,qa/norm(qa),'AbsTol',2e-9);
            t.verifyEqual(diagnostic,reference,'AbsTol',2e-12);
            metrics=[modelMetrics(s,Q,q,c,original),modelMetrics(s,Qa,qa,ca,reference)];
            t.verifyTrue(all(isfinite(metrics)));
            t.verifyEqual(norm(original),1,'AbsTol',1e-12);
            t.verifyEqual(norm(reference),1,'AbsTol',1e-12);
            if strcmp(scenario,'alvaClean')
                % Both methods must reproduce a representable clean model.
                t.verifyEqual(Q,-s.H,'AbsTol',2e-8);
                t.verifyEqual(Qa,-s.H,'AbsTol',2e-8);
                t.verifyEqual(q,s.trueG(:,end),'AbsTol',2e-8);
                t.verifyEqual(qa,s.trueG(:,end),'AbsTol',2e-8);
                t.verifyEqual(c,0,'AbsTol',2e-8);
                t.verifyEqual(ca,0,'AbsTol',2e-8);
            end
            fprintf(['AI_DENOISE method=%d case=%s prodF=%.12g prodG=%.12g ' ...
                'prodAngle=%.12g prodGain=%.12g aiF=%.12g aiG=%.12g ' ...
                'aiAngle=%.12g aiGain=%.12g\n'],method,scenario,metrics);
        end
        function defaultNewtonAndAiQHaveDifferentCleanTargets(t)
            s=makeScenario(t.Cloud,'alvaClean');
            evals=struct('X',s.X,'F',s.F,'G',s.G);
            config=struct('fixed_or_exact',1);
            weights=struct('w_xi',1,'wbar_xi',1);
            original=denoise(s.x,0,s.trueG(:,end),eye(2),{evals}, ...
                2,[],[],[],-inf(2,1),config,weights);
            reference=denoise_robust(s.x,0,s.trueG(:,end),eye(2),{evals}, ...
                2,[],[],[],-inf(2,1),config,weights);
            expectedNewton=s.H\s.trueG(:,end); expectedNewton=expectedNewton/norm(expectedNewton);
            expectedQ=s.trueG(:,end)/norm(s.trueG(:,end));
            t.verifyEqual(original,expectedNewton,'AbsTol',2e-9);
            t.verifyEqual(reference,expectedQ,'AbsTol',2e-9);
            t.verifyGreaterThan(norm(original-reference),.1);
            fprintf('AI_DENOISE_DEFAULT clean directionDifference=%.12g prodGain=%.12g aiGain=%.12g\n', ...
                norm(original-reference),s.f(s.x+original)-s.f(s.x), ...
                s.f(s.x+reference)-s.f(s.x));
        end
    end
end

function v=modelMetrics(s,Q,q,c,d)
    D=s.X-s.x;
    F=.5*sum(D.*(Q*D),1)+q'*D+c; G=Q*D+q;
    cosine=s.trueG(:,end)'*d/norm(s.trueG(:,end));
    angle=acosd(max(-1,min(1,cosine)));
    v=[norm(F-s.trueF)/sqrt(numel(F)), ...
        norm(G-s.trueG,'fro')/sqrt(numel(G)),angle,s.f(s.x+d)-s.f(s.x)];
end

function s=makeScenario(cloud,name)
    if startsWith(name,'ida')
        names={'idaQuadratic','idaCubic','idaSine'}; k=find(strcmp(name,names));
        [X,F,G,trueF,trueG]=cloud(k);
        H=[2 .3;.3 1.4]; b=[.8;.6]; f=@(x) .5*x'*H*x+b'*x;
        if k==2
            f=@(x) .5*x'*H*x+b'*x+.1*(x(1)^3-.5*x(2)^3);
        elseif k==3
            f=@(x) .5*x'*H*x+b'*x+.15*sin(x(1))+.1*cos(x(2));
        end
    else
        center=[.25;-.5]; gradient=[2;-1]; H=[2 .3;.3 1];
        [a,b]=ndgrid(-2:2,-2:2); offsets=[a(:)';b(:)']; X=center+offsets;
        trueF=gradient'*offsets-.5*sum(offsets.*(H*offsets),1);
        trueG=gradient-H*offsets; F=trueF; G=trueG;
        fi=[]; gi=[];
        switch name
            case 'alvaOneJoint', fi=1;gi=1;
            case 'alvaFunctionOnly', fi=1:3;
            case 'alvaGradientOnly', gi=1:3;
            case 'alvaFiveJoint', fi=1:5;gi=1:5;
        end
        F(fi)=F(fi)+1e4;
        G(:,gi)=G(:,gi)+repmat([1e4;-1e4],1,numel(gi));
        % Match both public APIs' removal/append of the current evaluation.
        middle=find(all(offsets==0,1)); order=[setdiff(1:size(X,2),middle,'stable'),middle];
        X=X(:,order);F=F(order);G=G(:,order);trueF=trueF(order);trueG=trueG(:,order);
        f=@(x) gradient'*(x-center)-.5*(x-center)'*H*(x-center);
    end
    s=struct('X',X,'F',F,'G',G,'trueF',trueF,'trueG',trueG,'x',X(:,end),'f',f,'H',H);
end
function writeSource(file,source)
    fid=fopen(file,'w');assert(fid>=0);
    cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
    fwrite(fid,source,'char');
end
