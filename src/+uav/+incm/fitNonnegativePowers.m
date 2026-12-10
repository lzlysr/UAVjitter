function [powers, diagnostics] = fitNonnegativePowers( ...
        Rx, candidateManifold, noisePower, lambdaFit, continuity, previous)
%FITNONNEGATIVEPOWERS 以非负Hermitian协方差拟合估计候选方向功率。
%   每个字典列对应a_q*a_q^H。矩阵经保Frobenius范数的实值
%   Hermitian向量化后，用带L2正则项的非负最小二乘估计候选功率。
%   可选时序项逐列给定非负权重和历史目标；零权重保留原始拟合。
%   本函数只使用观测、候选流形、噪声估计和算法历史，不读取真值。

validateInputs(Rx, candidateManifold, noisePower, lambdaFit);
M = size(Rx, 1);
Q = size(candidateManifold, 2);

inputHermitianResidual = norm(Rx - Rx', 'fro');
inputScale = max(norm(Rx, 'fro'), eps);
inputWasHermitian = inputHermitianResidual <= sqrt(eps) * inputScale;
residualCovariance = (Rx + Rx') / 2 - noisePower * eye(M);
target = hermitianVectorize(residualCovariance);

dictionary = zeros(numel(target), Q);
for candidateIndex = 1:Q
    candidate = candidateManifold(:, candidateIndex);
    dictionary(:, candidateIndex) = hermitianVectorize(candidate * candidate');
end

% 增广形式同时实现L2正则化和候选功率非负约束。
augmentedDictionary = [dictionary; sqrt(lambdaFit) * eye(Q)];
augmentedTarget = [target; zeros(Q, 1)];
if nargin >= 5 && any(continuity > 0)
    root = sqrt(continuity(:));
    augmentedDictionary = [augmentedDictionary; diag(root)];
    augmentedTarget = [augmentedTarget; root .* previous(:)];
end
% 等价候选可使活跃列秩亏。只在本次求解期间静音，退出状态留在诊断中，
% 由调用方原有的KKT检查决定是否接受功率解。
warningId = 'MATLAB:rankDeficientMatrix';
warningState = warning('query', warningId);
restoreWarning = onCleanup(@() warning(warningState));
warning('off', warningId);
options = optimset('Display', 'off');
[powers, ~, ~, exitFlag, solverOutput] = lsqnonneg( ...
    augmentedDictionary, augmentedTarget, options);
clear restoreWarning;

fitResidual = target - dictionary * powers;
regularizedResidual = augmentedTarget - augmentedDictionary * powers;
diagnostics = struct( ...
    'residualNorm', norm(fitResidual), ...
    'relativeResidual', norm(fitResidual) / max(norm(target), eps), ...
    'regularizedResidualNorm', norm(regularizedResidual), ...
    'dictionaryRank', rank(dictionary), ...
    'solverExitFlag', exitFlag, ...
    'solverIterations', solverOutput.iterations, ...
    'inputHermitianResidual', inputHermitianResidual, ...
    'inputWasHermitian', inputWasHermitian, ...
    'inputHermitianized', ~inputWasHermitian, ...
    'usedTruth', false);
end

function vector = hermitianVectorize(covariance)
%HERMITIANVECTORIZE 将Hermitian矩阵映射到保Frobenius范数的实向量。
M = size(covariance, 1);
lowerMask = tril(true(M), -1);
vector = [real(diag(covariance)); ...
    sqrt(2) * real(covariance(lowerMask)); ...
    sqrt(2) * imag(covariance(lowerMask))];
end

function validateInputs(Rx, candidateManifold, noisePower, lambdaFit)
%VALIDATEINPUTS 拒绝破坏协方差拟合数学合同的输入。
if ~isnumeric(Rx) || ~ismatrix(Rx) || size(Rx, 1) ~= size(Rx, 2) || ...
        isempty(Rx) || any(~isfinite(Rx), 'all')
    error('uav:incm:InvalidCovariance', ...
        'Rx must be a finite nonempty square covariance matrix.');
end
M = size(Rx, 1);
if ~isnumeric(candidateManifold) || ~ismatrix(candidateManifold) || ...
        size(candidateManifold, 1) ~= M || size(candidateManifold, 2) < 1 || ...
        any(~isfinite(candidateManifold), 'all')
    error('uav:incm:InvalidCandidateManifold', ...
        'candidateManifold must be a finite M-by-Q matrix with Q at least one.');
end
if ~isnumeric(noisePower) || ~isreal(noisePower) || ~isscalar(noisePower) || ...
        ~isfinite(noisePower) || noisePower < 0
    error('uav:incm:InvalidNoisePower', ...
        'noisePower must be a finite nonnegative real scalar.');
end
if ~isnumeric(lambdaFit) || ~isreal(lambdaFit) || ~isscalar(lambdaFit) || ...
        ~isfinite(lambdaFit) || lambdaFit < 0
    error('uav:incm:InvalidFitRegularization', ...
        'lambdaFit must be a finite nonnegative real scalar.');
end
end
