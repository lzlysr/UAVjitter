function [record, nextState] = runClassicMethods(obs, priorState, cfg, methodNames)
%RUNCLASSICMETHODS 在同一观测上运行用户选择的经典方法组合。
%   methodNames可从配置支持的方法中任意选择且保持给定顺序。除
%   Oracle外，所有方法只读取白名单观测、配置先验和自身上一周期状态；
%   真实INCM和真实导向矢量只在Oracle求权值及统一指标评价阶段使用。

methodNames = reshape(string(methodNames), 1, []);
% 历史MAT/脚本仍可使用旧名；输出统一记录新标识，语义重复仍会被拒绝。
methodNames=uav.config.canonicalMethodNames(methodNames);
validateMethodSelection(methodNames);
if ~isstruct(obs) || ~all(isfield(obs, {'X', 'Rx', 'pilot', 'truth'}))
    error('uav:experiment:InvalidObservation', ...
        'Classic methods require one generated observation with isolated truth.');
end
state = initializeState(priorState);
safeObservation = uav.experiment.algorithmObservation(obs);
aRef = cfg.derived.nominalSteeringReference;
methodCount = numel(methodNames);
sinrLinear = zeros(1, methodCount);
desiredGain = zeros(1, methodCount);
interferenceLeakage = zeros(1, methodCount);
unitNormDesiredGain = nan(1, methodCount);
unitNormInterferenceLeakage = nan(1, methodCount);
runtimeSec = zeros(1, methodCount);
incmNmse = nan(1, methodCount);
incmMinimumEigenvalue = nan(1, methodCount);
incmConditionNumber = nan(1, methodCount);
weights = complex(zeros(cfg.derived.M, methodCount));
diagnostics = cell(1, methodCount);
methodStatus = repmat("ok",1,methodCount);
notApplicableReason = strings(1,methodCount);

% 单周期解、被动时序解和导频判决均只在本次调用内复用。
% 三种方法无论如何排序，都只推进一次被动历史，并各自计入所用步骤的耗时。
refinedIncm = [];
refinedTime = 0;
passiveIncm = [];
service = [];
jointNames = ["incm_covfit_refined_temporal_joint","incm_covfit_refined_temporal_joint_feedback"];
needPeaks = any(ismember(methodNames,jointNames));
for methodIndex = 1:methodCount
    methodTimer = tic;
    reusedTime = 0;
    method = methodNames(methodIndex);
    estimatedIncm = [];
    switch method
        case "oracle"
            [weight, beamformingDiagnostics] = uav.beamforming.solve( ...
                "mvdr", obs.truth.trueIncm, obs.truth.trueASVs(:, 1), cfg);
            methodDiagnostics = struct('beamforming', beamformingDiagnostics, ...
                'truthAccess', "oracle-only");
        case "nsb"
            [weight, beamformingDiagnostics] = ...
                uav.beamforming.nullSteering(cfg.derived.nominalSteering, cfg);
            methodDiagnostics = struct('beamforming', beamformingDiagnostics, ...
                'directionSource', "configured-nominal-directions");
        case "frozen_mvdr"
            if isempty(state.frozenWeight)
                [state.frozenWeight, beamformingDiagnostics] = ...
                    uav.beamforming.solve("mvdr", safeObservation.Rx, aRef, cfg);
                initialized = true;
            else
                beamformingDiagnostics = struct('method', "mvdr", ...
                    'source', "first-period-frozen");
                initialized = false;
            end
            weight = state.frozenWeight;
            methodDiagnostics = struct('beamforming', beamformingDiagnostics, ...
                'initializedThisPeriod', initialized);
        case "scm_mvdr"
            [weight, beamformingDiagnostics] = uav.beamforming.solve( ...
                "mvdr", safeObservation.Rx, aRef, cfg);
            methodDiagnostics = struct('beamforming', beamformingDiagnostics);
        case "nlms"
            [weight, state.nlms, beamformingDiagnostics] = ...
                uav.beamforming.adaptiveReference( ...
                "nlms", safeObservation, state.nlms, cfg);
            methodDiagnostics = struct('beamforming', beamformingDiagnostics, ...
                'referenceSource', "known-desired-pilot");
        case "rls"
            [weight, state.rls, beamformingDiagnostics] = ...
                uav.beamforming.adaptiveReference( ...
                "rls", safeObservation, state.rls, cfg);
            methodDiagnostics = struct('beamforming', beamformingDiagnostics, ...
                'referenceSource', "known-desired-pilot");
        case "pi"
            [weight, beamformingDiagnostics] = ...
                uav.beamforming.powerInversion(safeObservation.Rx, cfg);
            methodDiagnostics = struct('beamforming', beamformingDiagnostics);
        case "dl_mvdr"
            [weight, beamformingDiagnostics] = uav.beamforming.solve( ...
                "dlmvdr", safeObservation.Rx, aRef, cfg);
            methodDiagnostics = struct('beamforming', beamformingDiagnostics);
        case "esp"
            [weight, beamformingDiagnostics] = ...
                uav.beamforming.eigenspaceProjection( ...
                safeObservation.Rx, aRef, cfg);
            methodDiagnostics = struct('beamforming', beamformingDiagnostics);
        case "wco"
            [weight, beamformingDiagnostics] = uav.beamforming.solve( ...
                "wco", safeObservation.Rx, aRef, cfg);
            methodDiagnostics = struct('beamforming', beamformingDiagnostics);
        case {"incm_integral_processed", "incm_integral_origin", "incm_capon_point", "incm_urglq"}
            % 重构方法全部接固定名义导向与标准MVDR，不叠加鲁棒求权增益。
            try
                [estimatedIncm, ~, reconstructionDiagnostics] = ...
                    uav.incm.reconstruct(method, safeObservation, [], cfg);
            catch exception
                if ismember(method,["incm_integral_origin","incm_capon_point","incm_urglq"]) && ...
                        strcmp(exception.identifier,'uav:incm:SingularSampleCovariance')
                    % 未加载Capon在秩亏SCM下不适用；不伪逆、不静默补加载。
                    methodStatus(methodIndex) = "not-applicable";
                    notApplicableReason(methodIndex) = "该Capon重构要求可逆协方差；当前矩阵秩亏或数值奇异";
                    sinrLinear(methodIndex)=NaN; desiredGain(methodIndex)=NaN;
                    interferenceLeakage(methodIndex)=NaN; weights(:,methodIndex)=NaN;
                    runtimeSec(methodIndex)=toc(methodTimer);
                    diagnostics{methodIndex}=struct('status',"not-applicable", ...
                        'reason',notApplicableReason(methodIndex),'usedTruth',false);
                    continue;
                end
                rethrow(exception);
            end
            [weight, beamformingDiagnostics] = uav.beamforming.solve( ...
                "mvdr", estimatedIncm, aRef, cfg);
            methodDiagnostics = struct( ...
                'reconstruction', reconstructionDiagnostics, ...
                'beamforming', beamformingDiagnostics);
        case {"incm_covfit", "incm_covfit_refined", "incm_covfit_refined_temporal", ...
                "incm_covfit_refined_temporal_joint","incm_covfit_refined_temporal_joint_feedback", ...
                "incm_covfit_refined_temporal_capon","incm_covfit_refined_temporal_hybrid", ...
                "incm_covfit_refined_temporal_capon_base","incm_covfit_refined_temporal_pure_subspace"}
            % 每个方法从名义参考开始，避免主动对准影响随后运行的被动方法。
            reference = aRef;
            if method=="incm_covfit"
                [estimatedIncm, reconstructionDiagnostics] = ...
                    uav.incm.upaCovfit(safeObservation, cfg);
            elseif method=="incm_covfit_refined_temporal_pure_subspace"
                [estimatedIncm,state.temporalPureSubspace,reconstructionDiagnostics] = ...
                    uav.incm.temporalCovfit(safeObservation,state.temporalPureSubspace,cfg,[],[],method);
            else
                if isempty(refinedIncm)
                    refinementTimer = tic;
                    if needPeaks
                        [refinedIncm,refinedDiagnostics,peaks] = uav.incm.localCovfit(safeObservation,cfg);
                    else
                        [refinedIncm,refinedDiagnostics] = uav.incm.localCovfit(safeObservation,cfg);
                    end
                    refinedTime = toc(refinementTimer);
                else
                    reusedTime = refinedTime;
                end
                if method=="incm_covfit_refined"
                    estimatedIncm = refinedIncm;
                    reconstructionDiagnostics = refinedDiagnostics;
                elseif method=="incm_covfit_refined_temporal" || ismember(method,jointNames)
                    if isempty(passiveIncm)
                        passiveTimer=tic;
                        [passiveIncm,state.temporalCovfit,passiveDiagnostics] = ...
                            uav.incm.temporalCovfit(safeObservation,state.temporalCovfit,cfg, ...
                            refinedIncm,refinedDiagnostics);
                        passiveTime=toc(passiveTimer);
                    else
                        reusedTime=reusedTime+passiveTime;
                    end
                    estimatedIncm=passiveIncm;
                    reconstructionDiagnostics=passiveDiagnostics;
                    if ismember(method,jointNames)
                        if isempty(service)
                            confirmTimer=tic;
                            service=uav.alignment.identify(safeObservation,cfg,peaks);
                            confirmTime=toc(confirmTimer);
                        else
                            reusedTime=reusedTime+confirmTime;
                        end
                        [estimatedIncm,reconstructionDiagnostics]=uav.alignment.joint( ...
                            safeObservation.Rx,cfg,passiveIncm,passiveDiagnostics, ...
                            endsWith(method,"_feedback"),service);
                        reference=service.reference;
                    end
                else
                    switch method
                        case "incm_covfit_refined_temporal_capon"
                            stateField = 'temporalCaponCovfit';
                        case "incm_covfit_refined_temporal_hybrid"
                            stateField = 'temporalHybridCovfit';
                        case "incm_covfit_refined_temporal_capon_base"
                            stateField = 'temporalSubspaceCaponBase';
                    end
                    [estimatedIncm,state.(stateField),reconstructionDiagnostics] = ...
                        uav.incm.temporalCovfit(safeObservation,state.(stateField),cfg, ...
                        refinedIncm,refinedDiagnostics,method);
                end
            end
            reconstructionDiagnostics.method = method;
            [weight, beamformingDiagnostics] = uav.beamforming.solve( ...
                "mvdr", estimatedIncm, reference, cfg);
            methodDiagnostics = struct( ...
                'reconstruction', reconstructionDiagnostics, ...
                'beamforming', beamformingDiagnostics);
    end
    runtimeSec(methodIndex) = toc(methodTimer) + reusedTime;
    metricTruth = obs.truth;
    if ~isempty(estimatedIncm)
        metricTruth.estimatedIncm = estimatedIncm;
    end
    methodMetrics = uav.metrics.evaluate(weight, metricTruth, cfg);
    sinrLinear(methodIndex) = methodMetrics.sinrLinear;
    desiredGain(methodIndex) = methodMetrics.desiredGain;
    interferenceLeakage(methodIndex) = methodMetrics.interferenceLeakage;
    unitNormDesiredGain(methodIndex) = methodMetrics.unitNormDesiredGain;
    unitNormInterferenceLeakage(methodIndex) = methodMetrics.unitNormInterferenceLeakage;
    if ~isempty(estimatedIncm)
        incmNmse(methodIndex) = methodMetrics.incmNmse;
        eigenvalues = real(eig((estimatedIncm + estimatedIncm') / 2));
        incmMinimumEigenvalue(methodIndex) = min(eigenvalues);
        incmConditionNumber(methodIndex) = cond(estimatedIncm);
    end
    weights(:, methodIndex) = weight;
    diagnostics{methodIndex} = methodDiagnostics;
end

signature = uav.util.snapshotSignature(obs.X);
record = struct( ...
    'methodNames', methodNames, ...
    'sinrLinear', sinrLinear, ...
    'desiredGain', desiredGain, ...
    'interferenceLeakage', interferenceLeakage, ...
    'unitNormDesiredGain', unitNormDesiredGain, ...
    'unitNormInterferenceLeakage', unitNormInterferenceLeakage, ...
    'runtimeSec', runtimeSec, ...
    'incmNmse', incmNmse, ...
    'incmMinimumEigenvalue', incmMinimumEigenvalue, ...
    'incmConditionNumber', incmConditionNumber, ...
    'weights', weights, ...
    'diagnostics', {diagnostics}, ...
    'methodStatus',methodStatus,'notApplicableReason',notApplicableReason, ...
    'snapshotSignatures', repmat(signature, methodCount, 1));
nextState = state;
end

function state = initializeState(priorState)
if isempty(priorState)
    state = struct('frozenWeight', [], 'nlms', [], 'rls', [], 'temporalCovfit', [], ...
        'temporalCaponCovfit', [], 'temporalHybridCovfit', [], ...
        'temporalSubspaceCaponBase', [], 'temporalPureSubspace', []);
    return;
end
required = {'frozenWeight', 'nlms', 'rls'};
if ~isstruct(priorState) || ~all(isfield(priorState, required))
    error('uav:experiment:InvalidClassicState', ...
        'Classic state must preserve frozen-MVDR, NLMS, and RLS states.');
end
state = priorState;
if ~isfield(state,'temporalCovfit'), state.temporalCovfit = []; end
if ~isfield(state,'temporalCaponCovfit'), state.temporalCaponCovfit = []; end
if ~isfield(state,'temporalHybridCovfit'), state.temporalHybridCovfit = []; end
if ~isfield(state,'temporalSubspaceCaponBase'), state.temporalSubspaceCaponBase = []; end
if ~isfield(state,'temporalPureSubspace'), state.temporalPureSubspace = []; end
end

function validateMethodSelection(methodNames)
allowed = ["oracle", "nsb", "frozen_mvdr", "scm_mvdr", "nlms", ...
    "rls", "pi", "dl_mvdr", "esp", "wco", "incm_covfit", "incm_covfit_refined", "incm_integral_processed", "incm_integral_origin", ...
    "incm_capon_point","incm_urglq","incm_covfit_refined_temporal","incm_covfit_refined_temporal_capon", ...
    "incm_covfit_refined_temporal_hybrid", ...
    "incm_covfit_refined_temporal_capon_base","incm_covfit_refined_temporal_pure_subspace", ...
    "incm_covfit_refined_temporal_joint","incm_covfit_refined_temporal_joint_feedback"];
if isempty(methodNames) || any(strlength(methodNames) == 0) || ...
        numel(unique(methodNames)) ~= numel(methodNames) || ...
        any(~ismember(methodNames, allowed))
    error('uav:experiment:InvalidClassicMethodSelection', ...
        'Classic methods must be a nonempty unique subset of supported names.');
end
end
