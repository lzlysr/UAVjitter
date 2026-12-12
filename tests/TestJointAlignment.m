classdef TestJointAlignment < matlab.unittest.TestCase
    % 主动对准只从当前观测确认服务峰，不改变下一周期的被动轨迹。
    methods (TestMethodSetup)
        function addPaths(testCase)
            root=fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'src')));
        end
    end

    methods (Test)
        function defaultsAndValidation(testCase)
            cfg=config("smoke");
            testCase.verifyEqual(cfg.incm.localCovfit.peakThresholdRatio,0.15);
            testCase.verifyEqual(cfg.incm.temporalCovfit.minimumTrackPowerRatio,0);
            testCase.verifyTrue(cfg.alignment.fallbackToNominal);
            testCase.verifyEqual(cfg.alignment.feedbackMinScore,0.30);
            testCase.verifyEqual(cfg.alignment.feedbackSimilarity,0.95);
            for field=["classicJitterMethodNames","classicSnapshotMethodNames","classicSnrMethodNames"]
                testCase.verifyTrue(all(ismember(methodsUnderTest(),cfg.experiments.(field))));
            end
            cfg.alignment.feedbackMinScore=1.1;
            testCase.verifyError(@() uav.config.validate(cfg),'uav:config:InvalidAlgorithmParameter');
        end

        function rejectionKeepsPassiveWeights(testCase)
            % 构造与全部阵元快拍正交的训练序列，保证没有任何候选能通过确认。
            cfg=config("smoke");
            cfg.timeline.L=32;
            cfg=uav.config.validate(cfg);
            scene=uav.scenario.generate(cfg,uav.util.makeStream(100,1));
            obs=uav.scenario.generatePeriod(cfg,scene,1,uav.util.makeStream(100,2));
            N=null(obs.X);
            obs.pilot=N(:,1)';
            record=uav.experiment.runClassicMethods(obs,[],cfg,methodsUnderTest());
            for j=2:3
                a=record.diagnostics{j}.reconstruction.alignment;
                testCase.verifyTrue(a.fallback);
                testCase.verifyFalse(a.feedbackApplied);
                testCase.verifyEqual(record.weights(:,j),record.weights(:,1));
            end
            cfg.alignment.fallbackToNominal=false;
            other=uav.experiment.runClassicMethods(obs,[],cfg,methodsUnderTest());
            a=other.diagnostics{3}.reconstruction.alignment;
            testCase.verifyFalse(a.fallback);
            testCase.verifyFalse(a.feedbackApplied);
        end

        function weakServiceAndEmptyInterference(testCase)
            % 弱峰虽低于被动门限，仍能通过导频识别。反馈移走唯一误分的服务峰。
            cfg=config("smoke");
            grid=cfg.derived.spectrumGrid;
            idx=[1,ceil(size(grid.manifold,2)/2)];
            A=grid.manifold(:,idx);
            pilot=[1 1 -1 -1];
            obs=struct('X',A*[10*[1 -1 1 -1];pilot],'pilot',pilot);
            peaks=struct('indices',idx,'values',[100,1]);
            service=uav.alignment.identify(obs,cfg,peaks);
            testCase.verifyTrue(service.confirmed);
            testCase.verifyEqual(service.reference,A(:,2));
            passive=struct('candidateManifold',A(:,2),'interfererCandidateNodes', ...
                service.direction.','temporalApplied',false,'noisePower',1);
            I=eye(cfg.derived.M);
            Rx=I+A(:,2)*A(:,2)';
            [R,d]=uav.alignment.joint(Rx,cfg,Rx,passive,true,service);
            testCase.verifyEqual(R,I);
            testCase.verifyTrue(d.alignment.feedbackApplied);
            testCase.verifyEqual(d.alignment.removed,1);
            testCase.verifyEmpty(d.interfererFittedPowers);
            obs.truth=struct();
            testCase.verifyError(@() uav.alignment.identify(obs,cfg,peaks),'uav:alignment:InvalidObservation');
        end

        function historyAndOrderIndependent(testCase)
            % 顺序倒置、独立运行、统一重构入口均应得到相同权值和轨迹。
            cfg=config("smoke");
            names=methodsUnderTest();
            scene=uav.scenario.generate(cfg,uav.util.makeStream(100,1));
            state=[];
            for k=1:3
                obs=uav.scenario.generatePeriod(cfg,scene,k,uav.util.makeStream(100,k+1));
                [allMethods,next]=uav.experiment.runClassicMethods(obs,state,cfg,names);
                [reverse,other]=uav.experiment.runClassicMethods(obs,state,cfg,flip(names));
                testCase.verifyEqual(reverse.weights,fliplr(allMethods.weights));
                testCase.verifyEqual(other,next);
                prior=[];
                if ~isempty(state),prior=state.temporalCovfit;end
                for j=2:3
                    [singleMethod,solo]=uav.experiment.runClassicMethods(obs,state,cfg,names(j));
                    testCase.verifyEqual(solo,next);
                    testCase.verifyEqual(singleMethod.weights,allMethods.weights(:,j));
                    [R,history,d]=uav.incm.reconstruct(names(j),uav.experiment.algorithmObservation(obs),prior,cfg);
                    testCase.verifyEqual(history,next.temporalCovfit);
                    w=uav.beamforming.solve("mvdr",R,d.alignment.reference,cfg);
                    testCase.verifyEqual(w,singleMethod.weights);
                end
                state=next;
            end
        end
    end
end

function names=methodsUnderTest()
names=["incm_covfit_refined_temporal","incm_covfit_refined_temporal_joint", ...
    "incm_covfit_refined_temporal_joint_feedback"];
end
