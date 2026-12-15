classdef testP1PcaHoldoutIsolation < matlab.unittest.TestCase
    % Req 49: a changed holdout must not alter fitted PCA components.
    methods (Test)
        function holdoutCannotChangeTrainingCovarianceOrSubspace(t)
            root=fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'model')));
            oldRng=rng; visible=get(groot,'defaultFigureVisible'); figures=findall(groot,'Type','figure');
            cleanup=onCleanup(@() restoreState(oldRng,visible,figures));
            set(groot,'defaultFigureVisible','off'); rng(31415);
            times=datenum(2020,1,1)+(0:23)'; cutoff=times(21);
            F=cumsum(randn(24,10),1); S=cumsum(randn(24,10),1);
            last=times+10;
            rng(2718);
            [trainingF,~,~,n,ef,Ef,total,eS,ES,totalS]=pcaIRS(times,F,S,times,last,cutoff);
            changedF=F; changedS=S;
            changedF(21:end,:)=1e4+100*changedF(21:end,:);
            changedS(21:end,:)=-1e4-50*changedS(21:end,:);
            rng(2718);
            [~,~,~,n2,ef2,Ef2,total2,eS2,ES2,totalS2]=pcaIRS(times,changedF,changedS,times,last,cutoff);
            t.verifyEqual([n n2],[20 20]);
            t.verifyEqual(ef2,ef,'AbsTol',1e-10);
            t.verifyEqual(eS2,eS,'AbsTol',1e-10);
            t.verifyEqual(Ef2*Ef2',Ef*Ef','AbsTol',1e-10);
            t.verifyEqual(ES2*ES2',ES*ES','AbsTol',1e-10);
            t.verifyEqual([total2 totalS2],[total totalS],'AbsTol',1e-10);
            % Full eigendecomposition is an independent oracle for the
            % truncated eigensolver on the training-only covariance.
            expected=sort(eig(cov(diff(trainingF(1:20,:),1,1))),'descend');
            t.verifyEqual(ef,expected(1:6),'AbsTol',1e-10);
        end
    end
end
function restoreState(state,visible,figures)
    delete(setdiff(findall(groot,'Type','figure'),figures));
    set(groot,'defaultFigureVisible',visible); rng(state);
end
