function cfg = validate(cfg)
%VALIDATE 校验配置并计算阵列、场景、功率和频谱网格派生量。
%   本函数既是输入防线，也是“原始参数->模型可直接使用参数”的转换层。
%   它不修改用户给出的物理含义，只规范空干扰向量和输出路径，并生成
%   cfg.derived。重复调用必须得到一致结果。

requiredSections = {'random', 'array', 'timeline', 'attitude', 'sources', ...
    'signal', 'spectrum', 'incm', 'beamforming', 'monteCarlo', 'experiments', ...
    'plot', 'output'};
for index = 1:numel(requiredSections)
    if ~isfield(cfg, requiredSections{index})
        error('uav:config:MissingSection', 'Missing configuration section "%s".', ...
            requiredSections{index});
    end
end

% 历史MAT字段兼容：输出统一为ulaGridSize；新字段显式存在时优先使用。
if isfield(cfg.spectrum,'ulaIntegrationGridSize')
    if ~isfield(cfg.spectrum,'ulaGridSize')
        cfg.spectrum.ulaGridSize=cfg.spectrum.ulaIntegrationGridSize;
    end
    cfg.spectrum=rmfield(cfg.spectrum,'ulaIntegrationGridSize');
end

% 旧方法标识兼容：只改名称，不改历史配置的物理参数；同义重复仍拒绝。
for field={"methodNames","exp02MethodNames","classicJitterMethodNames","classicSnapshotMethodNames","classicSnrMethodNames"}
    name=field{1};
    if isfield(cfg.experiments,name) && isstring(cfg.experiments.(name))
        cfg.experiments.(name)=uav.config.canonicalMethodNames(cfg.experiments.(name));
    end
end
% 第一组：阵列、时间、姿态、随机和网格的基本尺寸与范围检查。
validatePositiveInteger(cfg.array.Nx, 'array.Nx');
validatePositiveInteger(cfg.array.Ny, 'array.Ny');
isUla = cfg.array.Nx > 1 && cfg.array.Ny == 1;
% 新配置显式采用ULA方位角；缺少标记的历史MAT保留原三维投影语义。
ulaConvention="world_az_el_projection";
if isfield(cfg.array,'ulaDirectionConvention')
    ulaConvention=string(cfg.array.ulaDirectionConvention);
    if ~isscalar(ulaConvention) || ismissing(ulaConvention) || ...
            ~ismember(ulaConvention,["azimuth_broadside","world_az_el_projection"])
        error('uav:config:InvalidDirectionConvention','ULA方向约定必须为azimuth_broadside或历史world_az_el_projection。');
    end
end
useUlaAzimuth=isUla && ulaConvention=="azimuth_broadside";
validateFiniteVector(cfg.array.spacingOverLambda, 2, 'array.spacingOverLambda');
if any(cfg.array.spacingOverLambda <= 0)
    error('uav:config:NonPositiveSpacing', 'Array spacings must be positive.');
end
validatePositiveInteger(cfg.timeline.K, 'timeline.K');
validatePositiveInteger(cfg.timeline.L, 'timeline.L');
validateFiniteScalar(cfg.timeline.dtSec, 'timeline.dtSec');
if cfg.timeline.dtSec <= 0
    error('uav:config:NonPositiveDt', 'timeline.dtSec must be positive.');
end
validateFiniteVector(cfg.attitude.nominalDeg, 3, 'attitude.nominalDeg');
validateFiniteVector(cfg.attitude.stdDeg, 3, 'attitude.stdDeg');
if any(cfg.attitude.stdDeg < 0)
    error('uav:config:NegativeJitterStd', 'attitude.stdDeg must be nonnegative.');
end
validateFiniteVector(cfg.attitude.rho, 3, 'attitude.rho');
if any(abs(cfg.attitude.rho) >= 1)
    error('uav:config:InvalidRho', 'Each attitude correlation coefficient must lie in (-1, 1).');
end
validatePositiveInteger(cfg.random.baseSeed, 'random.baseSeed');
validatePositiveInteger(cfg.monteCarlo.nTrials, 'monteCarlo.nTrials');
validatePositiveInteger(cfg.spectrum.gridSize, 'spectrum.gridSize');
if cfg.spectrum.gridSize < 3 || mod(cfg.spectrum.gridSize, 2) == 0
    error('uav:config:InvalidPositiveInteger', ...
        'spectrum.gridSize must be an odd integer greater than or equal to three.');
end
if isfield(cfg.spectrum,'ulaGridSize')
    validatePositiveInteger(cfg.spectrum.ulaGridSize,'spectrum.ulaGridSize');
    if cfg.spectrum.ulaGridSize<3 || mod(cfg.spectrum.ulaGridSize,2)==0
        error('uav:config:InvalidPositiveInteger','ULA积分网格点数必须为不小于3的奇数。');
    end
end
validateAlgorithmParameters(cfg);
if isfield(cfg.incm,'localCovfit')
    % 普通版与细化版共用细化版参数；旧字段只作镜像，防止两套参数漂移。
    for field={'loadingRatio','fitRegularization','peakThresholdRatio','peakNmsRadiusBins','maximumCandidateCount'}
        cfg.incm.staticCovfit.(field{1})=cfg.incm.localCovfit.(field{1});
    end
end
% 第二组：功率、实验扫描和结果管理参数检查。
validateFiniteScalar(cfg.signal.snrDb, 'signal.snrDb');
validateFiniteScalar(cfg.signal.noisePower, 'signal.noisePower');
if cfg.signal.noisePower <= 0
    error('uav:config:NonPositiveNoisePower', 'signal.noisePower must be positive.');
end
validateFiniteVector(cfg.experiments.jitterSweepDeg, [], 'experiments.jitterSweepDeg');
validateFiniteVector(cfg.experiments.snapshotSweep, [], 'experiments.snapshotSweep');
if any(cfg.experiments.jitterSweepDeg < 0) || any(cfg.experiments.snapshotSweep <= 0)
    error('uav:config:InvalidSweep', 'Sweeps must contain nonnegative jitter and positive snapshots.');
end
validateExperimentParameters(cfg);

% UPA/历史ULA检查下半球；新ULA只使用第一列方位角，忽略高度角范围。
validateDirections(cfg.sources.desiredAzElDeg, 'desired',useUlaAzimuth);
if ~isequal(size(cfg.sources.desiredAzElDeg), [1, 2])
    error('uav:config:DesiredDirectionShape', 'Desired direction must be a 1-by-2 azimuth/elevation vector.');
end
if isempty(cfg.sources.interfererAzElDeg)
    cfg.sources.interfererAzElDeg = zeros(0, 2);
end
if size(cfg.sources.interfererAzElDeg, 2) ~= 2
    error('uav:config:InterfererDirectionShape', ...
        'Interferer directions must have two columns: azimuth and elevation.');
end
validateDirections(cfg.sources.interfererAzElDeg, 'interferer',useUlaAzimuth);

J = size(cfg.sources.interfererAzElDeg, 1);
% J由干扰方向行数自动推导；J=0时统一保存为1×0功率向量。
if J == 0 && isempty(cfg.sources.interfererInrDb)
    cfg.sources.interfererInrDb = zeros(1, 0);
else
    validateFiniteVector(cfg.sources.interfererInrDb, [], 'sources.interfererInrDb');
    cfg.sources.interfererInrDb = reshape(cfg.sources.interfererInrDb, 1, []);
end
if numel(cfg.sources.interfererInrDb) ~= J
    error('uav:config:InrLengthMismatch', ...
        'The number of interferer INR values must equal the number of interferer directions.');
end

azElDeg = [cfg.sources.desiredAzElDeg; cfg.sources.interfererAzElDeg];
% 名义姿态下预计算世界方向、阵列方向、方向余弦和所有源的名义流形。
if useUlaAzimuth
    % ULA正侧向取+y；如此零姿态下u_x=sin(配置方位角)，不再依赖高度角。
    phi=deg2rad(azElDeg(:,1)).';
    worldUnitVectors=[sin(phi);cos(phi);zeros(size(phi))];
else
    worldUnitVectors = azElToUnitVectors(azElDeg);
end
nominalRotation = rotationZYX(deg2rad(cfg.attitude.nominalDeg));
nominalArrayUnitVectors = nominalRotation.' * worldUnitVectors;
directionCosines = nominalArrayUnitVectors(1:2, :);
% 仅新增沿x轴的一维模式；不改变既有UPA及其他历史尺寸的处理路径。
arrayType = "UPA"; spatialDimension = 2;
if isUla
    arrayType = "ULA"; spatialDimension = 1;
end
nominalSteering = steeringReference(directionCosines, cfg.array.Nx, cfg.array.Ny, ...
    cfg.array.spacingOverLambda);
[gridAxis, xiX, xiY, visibleMask, visibleLinearIndices, ...
    gridDirectionCosines, gridManifold, gridCellArea] = spectrumGrid(cfg);

% SNR/INR均相对于配置噪声功率定义，进入模型后转换为线性功率。
noisePower = cfg.signal.noisePower;
desiredPower = noisePower * 10^(cfg.signal.snrDb / 10);
interfererPowers = noisePower * 10.^(cfg.sources.interfererInrDb(:).' / 10);
defaultRootDir = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
% 若调用者显式配置临时输出目录，则保留该目录；否则落到工程根目录。
rootDir = configuredOutputPath(cfg.output, 'rootDir', defaultRootDir);
cfg.output = struct( ...
    'rootDir', rootDir, ...
    'cacheDir', configuredOutputPath(cfg.output, 'cacheDir', ...
        fullfile(rootDir, 'data', 'cache')), ...
    'rawDir', configuredOutputPath(cfg.output, 'rawDir', ...
        fullfile(rootDir, 'results', 'raw')), ...
    'figureDir', configuredOutputPath(cfg.output, 'figureDir', ...
        fullfile(rootDir, 'results', 'figures')), ...
    'tableDir', configuredOutputPath(cfg.output, 'tableDir', ...
        fullfile(rootDir, 'results', 'tables')), ...
    'logDir', configuredOutputPath(cfg.output, 'logDir', ...
        fullfile(rootDir, 'results', 'logs')), ...
    'overwrite', cfg.output.overwrite);
% 派生量只由上面的已校验原始参数计算，不允许算法反向修改。
cfg.derived = struct( ...
    'arrayType', arrayType, ...
    'spatialDimension', spatialDimension, ...
    'M', cfg.array.Nx * cfg.array.Ny, ...
    'J', J, ...
    'noisePower', noisePower, ...
    'desiredPower', desiredPower, ...
    'interfererPowers', interfererPowers, ...
    'sourcePowers', [desiredPower, interfererPowers], ...
    'worldUnitVectors', worldUnitVectors, ...
    'nominalRotation', nominalRotation, ...
    'nominalArrayUnitVectors', nominalArrayUnitVectors, ...
    'nominalDirectionCosines', directionCosines, ...
    'nominalSteering', nominalSteering, ...
    'nominalSteeringReference', nominalSteering(:, 1), ...
    'spectrumGrid', struct( ...
        'axis', gridAxis, ...
        'xiX', xiX, ...
        'xiY', xiY, ...
        'visibleMask', visibleMask, ...
        'visibleLinearIndices', visibleLinearIndices, ...
        'directionCosines', gridDirectionCosines, ...
        'manifold', gridManifold, ...
        'cellArea', gridCellArea));
% 老字段cellArea保留兼容，但ULA中表示角度单元长度，不是二维面积。
grid = cfg.derived.spectrumGrid;
grid.dimension = spatialDimension;
grid.weights = gridCellArea * ones(numel(grid.visibleLinearIndices), 1);
if isUla
    grid.coordinate = "theta=asin(u_x)";
    grid.measure = "dtheta";
    grid.thetaRad = grid.axis;
    grid.step = pi / cfg.spectrum.gridSize;
else
    grid.coordinate = "[xi_x,xi_y]";
    grid.measure = "dxi_x_dxi_y";
    grid.thetaRad = [];
    grid.step = 2 / (cfg.spectrum.gridSize - 1);
end
cfg.derived.spectrumGrid = grid;
if isUla && isfield(cfg.spectrum,'ulaGridSize')
    % 独立缓存ULA四种静态重构共用的高密度节点，temporal保留基础谱网格。
    integralGrid=grid;
    [integralGrid.axis,integralGrid.xiX,integralGrid.xiY,integralGrid.visibleMask, ...
        integralGrid.visibleLinearIndices,integralGrid.directionCosines, ...
        integralGrid.manifold,integralGrid.cellArea]=spectrumGrid(cfg,cfg.spectrum.ulaGridSize);
    integralGrid.thetaRad=integralGrid.axis;
    integralGrid.step=integralGrid.cellArea;
    integralGrid.weights=integralGrid.step*ones(numel(integralGrid.visibleLinearIndices),1);
    cfg.derived.ulaIntegrationGrid=integralGrid;
end
cfg.derived.desiredExclusionHalfWidthDeg = uav.spectrum.desiredExclusionHalfWidth(cfg);
if isUla
    % 仅配置诊断：记录名义干扰与期望区的投影重叠，不参与算法选峰。
    sourceAngles = asin(max(-1, min(1, directionCosines(1, :))));
    cfg.derived.ulaGeometry = struct('nominalAnglesRad', sourceAngles, ...
        'directionConvention',ulaConvention,'heightIgnored',useUlaAzimuth, ...
        'interferersInsideDesiredSector', ...
        abs(sourceAngles(2:end)-sourceAngles(1)) <= deg2rad(cfg.derived.desiredExclusionHalfWidthDeg));
end
end

function [axisValues, xiX, xiY, visibleMask, visibleIndices, ...
        directionCosines, manifold, cellArea] = spectrumGrid(cfg,gridSize)
%SPECTRUMGRID 预计算UPA二维网格或x轴ULA一维角网格及对应流形。
% 同一构造器用于候选网格和独立积分网格，不修改调用者参数。
if nargin<2,gridSize=cfg.spectrum.gridSize;end
if cfg.array.Nx > 1 && cfg.array.Ny == 1
    % 中点角网格避开端点；sin(theta)直接匹配x轴ULA的相位投影。
    step = pi / gridSize;
    axisValues = -pi/2 + step/2 + step*(0:gridSize-1);
    xiX = sin(axisValues); xiY = zeros(size(xiX));
    visibleMask = true(size(xiX));
else
    axisValues = linspace(-1, 1, gridSize);
    [xiX, xiY] = meshgrid(axisValues, axisValues);
    visibleMask = xiX.^2 + xiY.^2 <= 1;
end
visibleIndices = find(visibleMask);
visibleIndices = visibleIndices(:);
% MATLAB对行向量索引会保持行形状，不能依赖二维矩阵时的隐式列形状。
directionCosines = [reshape(xiX(visibleIndices),1,[]);reshape(xiY(visibleIndices),1,[])];
manifold = steeringReference(directionCosines, cfg.array.Nx, cfg.array.Ny, ...
    cfg.array.spacingOverLambda);
gridStep = axisValues(2) - axisValues(1);
if cfg.array.Nx > 1 && cfg.array.Ny == 1
    cellArea = pi / gridSize;
else
    cellArea = gridStep^2;
end
end

function pathValue = configuredOutputPath(output, field, defaultValue)
%CONFIGUREDOUTPUTPATH 保留合法的调用者自定义目录，否则使用工程默认目录。
if ~isfield(output, field) || isempty(output.(field))
    pathValue = defaultValue;
    return;
end
candidate = output.(field);
if ~(ischar(candidate) && isrow(candidate)) && ...
        ~(isstring(candidate) && isscalar(candidate) && ~ismissing(candidate))
    error('uav:config:InvalidExperimentParameter', ...
        'output.%s must be a nonmissing character vector or string scalar.', field);
end
pathValue = char(candidate);
if isempty(strtrim(pathValue))
    error('uav:config:InvalidExperimentParameter', ...
        'output.%s must not be empty.', field);
end
end

function validatePositiveInteger(value, name)
if ~isscalar(value) || ~isfinite(value) || value <= 0 || value ~= floor(value)
    error('uav:config:InvalidPositiveInteger', '%s must be a positive integer.', name);
end
end

function validateFiniteScalar(value, name)
if ~isscalar(value) || ~isfinite(value)
    error('uav:config:InvalidScalar', '%s must be a finite scalar.', name);
end
end

function validateFiniteVector(value, expectedLength, name)
if ~isvector(value) || ~isnumeric(value) || any(~isfinite(value)) || ...
        (~isempty(expectedLength) && numel(value) ~= expectedLength)
    error('uav:config:InvalidVector', '%s must be a finite vector of the required length.', name);
end
end

function validateAlgorithmParameters(cfg)
if isfield(cfg.spectrum,'ulaDesiredExclusionHalfWidthDeg')
    validateAlgorithmFiniteScalar(cfg.spectrum.ulaDesiredExclusionHalfWidthDeg, ...
        'spectrum.ulaDesiredExclusionHalfWidthDeg');
    if cfg.spectrum.ulaDesiredExclusionHalfWidthDeg<0 || cfg.spectrum.ulaDesiredExclusionHalfWidthDeg>=90
        error('uav:config:InvalidAlgorithmParameter','ULA期望排除半宽必须位于[0,90)度。');
    end
end
validateAlgorithmFiniteScalar(cfg.spectrum.desiredExclusionHalfWidthDeg, ...
    'spectrum.desiredExclusionHalfWidthDeg');
if cfg.spectrum.desiredExclusionHalfWidthDeg < 0 || ...
        cfg.spectrum.desiredExclusionHalfWidthDeg >= 90
    error('uav:config:InvalidAlgorithmParameter', ...
        'The desired exclusion half width must lie in [0, 90) degrees.');
end

validateNonnegativeFiniteScalar(cfg.spectrum.diagonalLoading, 'spectrum.diagonalLoading');
validatePositiveFiniteScalar(cfg.spectrum.noiseEigenvalueFraction, ...
    'spectrum.noiseEigenvalueFraction');
if cfg.spectrum.noiseEigenvalueFraction > 1
    error('uav:config:InvalidAlgorithmParameter', ...
        'spectrum.noiseEigenvalueFraction must not exceed one.');
end
validateAlgorithmIntegerVector(cfg.spectrum.alignmentMaxShiftBins, 2, ...
    'spectrum.alignmentMaxShiftBins', false);
validateUnitIntervalScalar(cfg.spectrum.alignmentMinCorrelation, ...
    'spectrum.alignmentMinCorrelation', true);
validateUnitIntervalScalar(cfg.spectrum.alignmentAmbiguityMargin, ...
    'spectrum.alignmentAmbiguityMargin', true);
validateAlgorithmIntegerScalar(cfg.spectrum.alignmentMinimumOverlap, ...
    'spectrum.alignmentMinimumOverlap', true);
if cfg.spectrum.alignmentMinimumOverlap < 2
    error('uav:config:InvalidAlgorithmParameter', ...
        'spectrum.alignmentMinimumOverlap must be at least two.');
end
validateUnitIntervalScalar(cfg.spectrum.peakThresholdRatio, ...
    'spectrum.peakThresholdRatio', true);
validateAlgorithmIntegerScalar(cfg.spectrum.peakNmsRadiusBins, ...
    'spectrum.peakNmsRadiusBins', false);
validateAlgorithmIntegerScalar(cfg.spectrum.quadratureCoarseStride, ...
    'spectrum.quadratureCoarseStride', true);
validateAlgorithmIntegerScalar(cfg.spectrum.quadratureFineRadiusBins, ...
    'spectrum.quadratureFineRadiusBins', false);
validateAlgorithmIntegerScalar(cfg.spectrum.quadratureRefinement, ...
    'spectrum.quadratureRefinement', true);
if cfg.spectrum.quadratureRefinement <= 1
    error('uav:config:InvalidAlgorithmParameter', ...
        'spectrum.quadratureRefinement must be greater than one.');
end
validatePositiveFiniteScalar(cfg.spectrum.quadratureDedupTolerance, ...
    'spectrum.quadratureDedupTolerance');
gridStep = 2 / (cfg.spectrum.gridSize - 1);
maximumDedupTolerance = gridStep / (2 * cfg.spectrum.quadratureRefinement);
if cfg.spectrum.quadratureDedupTolerance > maximumDedupTolerance
    error('uav:config:InvalidAlgorithmParameter', ...
        ['spectrum.quadratureDedupTolerance must not exceed half the ' ...
        'fine-node spacing.']);
end
validateAlgorithmFiniteScalar(cfg.incm.shrinkage, 'incm.shrinkage');
if cfg.incm.shrinkage < 0 || cfg.incm.shrinkage > 1
    error('uav:config:InvalidAlgorithmParameter', ...
        'incm.shrinkage must lie in [0, 1].');
end
validatePositiveFiniteScalar(cfg.incm.eigenvalueFloorRatio, ...
    'incm.eigenvalueFloorRatio');
if cfg.incm.eigenvalueFloorRatio > 1
    error('uav:config:InvalidAlgorithmParameter', ...
        'incm.eigenvalueFloorRatio must not exceed one.');
end
validatePositiveFiniteScalar(cfg.incm.noiseFloorRatio, 'incm.noiseFloorRatio');
if cfg.incm.noiseFloorRatio > 1
    error('uav:config:InvalidAlgorithmParameter', ...
        'incm.noiseFloorRatio must not exceed one.');
end
validateNonnegativeFiniteScalar(cfg.incm.lambdaS, 'incm.lambdaS');
validateNonnegativeFiniteScalar(cfg.incm.lambdaT, 'incm.lambdaT');
validateCaponReconstruction(cfg);
if ~isfield(cfg.incm, 'staticCovfit') || ~isstruct(cfg.incm.staticCovfit)
    error('uav:config:InvalidAlgorithmParameter', ...
        'incm.staticCovfit must be a configuration structure.');
end
staticCovfit = cfg.incm.staticCovfit;
requiredCovfitFields = {'loadingRatio', 'fitRegularization', ...
    'peakThresholdRatio', 'peakNmsRadiusBins', 'maximumCandidateCount'};
if ~all(isfield(staticCovfit, requiredCovfitFields))
    error('uav:config:InvalidAlgorithmParameter', ...
        'incm.staticCovfit is missing required covariance-fitting fields.');
end
validateNonnegativeFiniteScalar(staticCovfit.loadingRatio, ...
    'incm.staticCovfit.loadingRatio');
validateNonnegativeFiniteScalar(staticCovfit.fitRegularization, ...
    'incm.staticCovfit.fitRegularization');
validateAlgorithmFiniteScalar(staticCovfit.peakThresholdRatio, ...
    'incm.staticCovfit.peakThresholdRatio');
if staticCovfit.peakThresholdRatio <= 0 || staticCovfit.peakThresholdRatio > 1
    error('uav:config:InvalidAlgorithmParameter', ...
        'incm.staticCovfit.peakThresholdRatio must lie in (0, 1].');
end
validateAlgorithmIntegerScalar(staticCovfit.peakNmsRadiusBins, ...
    'incm.staticCovfit.peakNmsRadiusBins', false);
validateAlgorithmIntegerScalar(staticCovfit.maximumCandidateCount, ...
    'incm.staticCovfit.maximumCandidateCount', true);
validateAblationSwitches(cfg.incm.ablation);
% 老MAT没有局部细化字段时仍可验证和重跑旧方法；新方法必须提供独立配置。
if isfield(cfg.incm,'localCovfit')
    local=cfg.incm.localCovfit;
    fields={'loadingRatio','fitRegularization','peakThresholdRatio', ...
        'peakNmsRadiusBins','maximumCandidateCount','radiusBins','kktTolerance','solver'};
    if ~isstruct(local) || ~all(isfield(local,fields))
        error('uav:config:InvalidAlgorithmParameter','incm.localCovfit配置字段不完整。');
    end
    validateNonnegativeFiniteScalar(local.loadingRatio,'incm.localCovfit.loadingRatio');
    validateNonnegativeFiniteScalar(local.fitRegularization,'incm.localCovfit.fitRegularization');
    validatePositiveFiniteScalar(local.peakThresholdRatio,'incm.localCovfit.peakThresholdRatio');
    if local.peakThresholdRatio>1
        error('uav:config:InvalidAlgorithmParameter','局部峰门限比例不能超过1。');
    end
    validateAlgorithmIntegerScalar(local.peakNmsRadiusBins,'incm.localCovfit.peakNmsRadiusBins',false);
    validateAlgorithmIntegerScalar(local.maximumCandidateCount,'incm.localCovfit.maximumCandidateCount',true);
    validatePositiveFiniteScalar(local.radiusBins,'incm.localCovfit.radiusBins');
    validatePositiveFiniteScalar(local.kktTolerance,'incm.localCovfit.kktTolerance');
    solverFields={'maxIterations','optimalityTolerance','constraintTolerance','stepTolerance','feasibilityTolerance'};
    if ~isstruct(local.solver) || ~all(isfield(local.solver,solverFields))
        error('uav:config:InvalidAlgorithmParameter','局部细化求解器配置字段不完整。');
    end
    for field=solverFields
        validatePositiveFiniteScalar(local.solver.(field{1}),['incm.localCovfit.solver.' field{1}]);
    end
    validateAlgorithmIntegerScalar(local.solver.maxIterations,'incm.localCovfit.solver.maxIterations',true);
end
if isfield(cfg.incm,'temporalCovfit')
    temporal = cfg.incm.temporalCovfit;
    fields = {'associationDistance','mergeDistance','minimumModeToNoise', ...
        'minimumTrackPowerRatio','maximumPowerRatio','modeRefinementIterations','powerContinuityWeight'};
    if ~isstruct(temporal) || ~all(isfield(temporal,fields))
        error('uav:config:InvalidAlgorithmParameter','incm.temporalCovfit配置字段不完整。');
    end
    if isfield(temporal,'resolveDesiredPeakConflict') && ...
            ~(islogical(temporal.resolveDesiredPeakConflict) && isscalar(temporal.resolveDesiredPeakConflict))
        error('uav:config:InvalidAlgorithmParameter','期望峰冲突开关必须为逻辑标量。');
    end
    validatePositiveFiniteScalar(temporal.associationDistance,'incm.temporalCovfit.associationDistance');
    validatePositiveFiniteScalar(temporal.mergeDistance,'incm.temporalCovfit.mergeDistance');
    validatePositiveFiniteScalar(temporal.minimumModeToNoise,'incm.temporalCovfit.minimumModeToNoise');
    validateUnitIntervalScalar(temporal.minimumTrackPowerRatio,'incm.temporalCovfit.minimumTrackPowerRatio',true);
    validatePositiveFiniteScalar(temporal.maximumPowerRatio,'incm.temporalCovfit.maximumPowerRatio');
    if temporal.maximumPowerRatio < 1 || temporal.mergeDistance > temporal.associationDistance
        error('uav:config:InvalidAlgorithmParameter','时序CovFit的功率比或方向关联门限不一致。');
    end
    validateAlgorithmIntegerScalar(temporal.modeRefinementIterations, ...
        'incm.temporalCovfit.modeRefinementIterations',false);
    validateNonnegativeFiniteScalar(temporal.powerContinuityWeight,'incm.temporalCovfit.powerContinuityWeight');
end
validateNonnegativeFiniteScalar(cfg.beamforming.diagonalLoading, ...
    'beamforming.diagonalLoading');
validateNonnegativeFiniteScalar(cfg.beamforming.epsilonS, 'beamforming.epsilonS');
validateNonnegativeFiniteScalar(cfg.beamforming.gamma, 'beamforming.gamma');
validatePositiveFiniteScalar(cfg.beamforming.covariancePsdTolerance, ...
    'beamforming.covariancePsdTolerance');
validatePositiveFiniteScalar(cfg.beamforming.minimumReciprocalCondition, ...
    'beamforming.minimumReciprocalCondition');
if cfg.beamforming.minimumReciprocalCondition >= 1
    error('uav:config:InvalidAlgorithmParameter', ...
        'beamforming.minimumReciprocalCondition must lie in (0, 1).');
end
validateClassicBeamforming(cfg);
validatePositiveFiniteScalar(cfg.beamforming.solver.optimalityTolerance, ...
    'beamforming.solver.optimalityTolerance');
validatePositiveFiniteScalar(cfg.beamforming.solver.constraintTolerance, ...
    'beamforming.solver.constraintTolerance');
validatePositiveFiniteScalar(cfg.beamforming.solver.stepTolerance, ...
    'beamforming.solver.stepTolerance');
validatePositiveFiniteScalar(cfg.beamforming.solver.initialInteriorMargin, ...
    'beamforming.solver.initialInteriorMargin');
validatePositiveFiniteScalar(cfg.beamforming.solver.feasibilityTolerance, ...
    'beamforming.solver.feasibilityTolerance');
validateAlgorithmIntegerScalar(cfg.beamforming.solver.maxIterations, ...
    'beamforming.solver.maxIterations', true);
validateFiniteVector(cfg.beamforming.calibration.designJitterStdDeg, 3, ...
    'beamforming.calibration.designJitterStdDeg');
if isfield(cfg.beamforming.calibration,'ulaSquaredRadiusScale')
    validateUnitIntervalScalar(cfg.beamforming.calibration.ulaSquaredRadiusScale, ...
        'beamforming.calibration.ulaSquaredRadiusScale',false);
    if cfg.beamforming.calibration.ulaSquaredRadiusScale >= 1
        error('uav:config:InvalidAlgorithmParameter','ULA半径平方比例必须严格小于1。');
    end
end
if any(cfg.beamforming.calibration.designJitterStdDeg < 0)
    error('uav:config:InvalidAlgorithmParameter', ...
        'beamforming.calibration.designJitterStdDeg must be nonnegative.');
end
validateAlgorithmFiniteScalar(cfg.beamforming.calibration.quantile, ...
    'beamforming.calibration.quantile');
if cfg.beamforming.calibration.quantile <= 0 || ...
        cfg.beamforming.calibration.quantile >= 1
    error('uav:config:InvalidAlgorithmParameter', ...
        'beamforming.calibration.quantile must lie in (0, 1).');
end
validateAlgorithmIntegerScalar(cfg.beamforming.calibration.sampleCount, ...
    'beamforming.calibration.sampleCount', true);
validateAlgorithmIntegerScalar(cfg.beamforming.calibration.substream, ...
    'beamforming.calibration.substream', true);
end

function validateCaponReconstruction(cfg)
% 新字段可缺省以重放历史MAT；只要提供就检查，选用新方法时另查必需字段。
if isfield(cfg.incm,'caponCandidates')
    s=cfg.incm.caponCandidates;
    required={'loadingRatio','peakThresholdRatio','peakNmsRadiusBins','maximumCandidateCount'};
    if ~isstruct(s) || ~all(isfield(s,required))
        error('uav:config:InvalidAlgorithmParameter','caponCandidates候选参数不完整。');
    end
    validatePositiveFiniteScalar(s.loadingRatio,'incm.caponCandidates.loadingRatio');
    validatePositiveFiniteScalar(s.peakThresholdRatio,'incm.caponCandidates.peakThresholdRatio');
    if s.peakThresholdRatio>1
        error('uav:config:InvalidAlgorithmParameter','干扰峰门限比例必须不超过1。');
    end
    validateAlgorithmIntegerScalar(s.peakNmsRadiusBins,'incm.caponCandidates.peakNmsRadiusBins',false);
    validateAlgorithmIntegerScalar(s.maximumCandidateCount,'incm.caponCandidates.maximumCandidateCount',true);
end
for name={'caponPoint','urglq'}
    if ~isfield(cfg.incm,name{1}),continue;end
    s=cfg.incm.(name{1});
    if ~isstruct(s) || ~isfield(s,'powerLoadingRatio')
        error('uav:config:InvalidAlgorithmParameter','新增Capon方法缺少powerLoadingRatio。');
    end
    validateNonnegativeFiniteScalar(s.powerLoadingRatio,['incm.' name{1} '.powerLoadingRatio']);
end
if isfield(cfg.incm,'urglq')
    s=cfg.incm.urglq;
    if ~all(isfield(s,{'quadratureOrder','ulaHalfWidthDeg','upaAzElHalfWidthDeg','upaMeasure'}))
        error('uav:config:InvalidAlgorithmParameter','URGLQ局部求积参数不完整。');
    end
    validateAlgorithmIntegerScalar(s.quadratureOrder,'incm.urglq.quadratureOrder',true);
    validatePositiveFiniteScalar(s.ulaHalfWidthDeg,'incm.urglq.ulaHalfWidthDeg');
    validateFiniteVector(s.upaAzElHalfWidthDeg,2,'incm.urglq.upaAzElHalfWidthDeg');
    if s.ulaHalfWidthDeg>90 || any(s.upaAzElHalfWidthDeg<=0) || ...
            s.upaAzElHalfWidthDeg(1)>180 || s.upaAzElHalfWidthDeg(2)>90
        error('uav:config:InvalidAlgorithmParameter','URGLQ局部角域半宽超出合法角度范围。');
    end
    if ~isstring(s.upaMeasure) || ~isscalar(s.upaMeasure) || ismissing(s.upaMeasure) || s.upaMeasure~="solid_angle"
        error('uav:config:InvalidAlgorithmParameter','当前URGLQ的UPA扩展明确使用solid_angle。');
    end
end
end

function validateClassicBeamforming(cfg)
%VALIDATECLASSICBEAMFORMING 校验经典基线的可复现实验参数。
classic = cfg.beamforming.classic;
required = {'nlms', 'rls', 'pi', 'esp'};
if ~isstruct(classic) || ~all(isfield(classic, required))
    error('uav:config:InvalidAlgorithmParameter', ...
        'beamforming.classic must provide NLMS, RLS, PI, and ESP controls.');
end
validatePositiveFiniteScalar(classic.nlms.stepSize, ...
    'beamforming.classic.nlms.stepSize');
if classic.nlms.stepSize >= 2
    error('uav:config:InvalidAlgorithmParameter', ...
        'The classical NLMS step size must lie in (0, 2).');
end
validatePositiveFiniteScalar(classic.nlms.regularization, ...
    'beamforming.classic.nlms.regularization');
validatePositiveFiniteScalar(classic.rls.forgettingFactor, ...
    'beamforming.classic.rls.forgettingFactor');
if classic.rls.forgettingFactor > 1
    error('uav:config:InvalidAlgorithmParameter', ...
        'The classical RLS forgetting factor must lie in (0, 1].');
end
validatePositiveFiniteScalar(classic.rls.initialInverseScale, ...
    'beamforming.classic.rls.initialInverseScale');
validateAlgorithmIntegerScalar(classic.pi.referenceElement, ...
    'beamforming.classic.pi.referenceElement', true);
arraySize = cfg.array.Nx * cfg.array.Ny;
if classic.pi.referenceElement > arraySize
    error('uav:config:InvalidAlgorithmParameter', ...
        'The PI reference element must not exceed the array size.');
end
validateAlgorithmIntegerScalar(classic.esp.signalSubspaceDimension, ...
    'beamforming.classic.esp.signalSubspaceDimension', true);
end

function validateExperimentParameters(cfg)
jointMethods = ["incm_covfit_refined_joint","incm_covfit_refined_joint_feedback"];
expectedMethods = ["oracle", "frozen", "scm", "dl", "incm_integral_processed", "temporal"];
allowedExp02Methods = expectedMethods;
allowedClassicMethods = ["oracle", "nsb", "frozen_mvdr", "scm_mvdr", ...
    "nlms", "rls", "pi", "dl_mvdr", "esp", "wco", ...
    "incm_covfit", "incm_covfit_refined", "incm_integral_processed", "incm_integral_origin", ...
    "incm_capon_point","incm_urglq","incm_covfit_refined_temporal","incm_covfit_refined_temporal_capon", ...
    "incm_covfit_refined_temporal_hybrid", ...
    "incm_covfit_refined_temporal_capon_base","incm_covfit_refined_temporal_pure_subspace",jointMethods];
expectedAblations = ["full", "lambda_t_zero", "identity_alignment", ...
    "uniform_quadrature", "no_structure", "pilot_projection"];
if ~isstring(cfg.experiments.methodNames) || ...
        ~isequal(reshape(cfg.experiments.methodNames, 1, []), expectedMethods) || ...
        ~isstring(cfg.experiments.ablationNames) || ...
        ~isequal(reshape(cfg.experiments.ablationNames, 1, []), expectedAblations)
    experimentError('Method and ablation names must match the fixed Task 5 contract.');
end
exp02Methods = reshape(cfg.experiments.exp02MethodNames, 1, []);
if ~isstring(cfg.experiments.exp02MethodNames) || ...
        isempty(exp02Methods) || any(strlength(exp02Methods) == 0) || ...
        numel(unique(exp02Methods)) ~= numel(exp02Methods) || ...
        any(~ismember(exp02Methods, allowedExp02Methods))
    experimentError(['experiments.exp02MethodNames must be a nonempty ' ...
        'unique subset of the six Experiment 2 methods.']);
end
classicMethods = reshape(cfg.experiments.classicJitterMethodNames, 1, []);
if ~isstring(cfg.experiments.classicJitterMethodNames) || ...
        isempty(classicMethods) || any(strlength(classicMethods) == 0) || ...
        numel(unique(classicMethods)) ~= numel(classicMethods) || ...
        any(~ismember(classicMethods, allowedClassicMethods))
    experimentError(['experiments.classicJitterMethodNames must be a nonempty ' ...
        'unique subset of the supported classic methods.']);
end
validateClassicTuning(cfg.experiments.classicTuning);
selectedClassicMethods=[classicMethods,reshape(cfg.experiments.classicSnapshotMethodNames,1,[])];
if isfield(cfg.experiments,'classicSnrMethodNames')
    selectedClassicMethods=[selectedClassicMethods,reshape(cfg.experiments.classicSnrMethodNames,1,[])];
end
if any(ismember(selectedClassicMethods,["incm_covfit","incm_covfit_refined","incm_covfit_refined_temporal", ...
        "incm_covfit_refined_temporal_capon","incm_covfit_refined_temporal_hybrid", ...
        "incm_covfit_refined_temporal_capon_base","incm_covfit_refined_temporal_pure_subspace",jointMethods])) && ...
        ~isfield(cfg.incm,'localCovfit')
    experimentError('选择任一种CovFit时必须提供共用incm.localCovfit配置。');
end
if any(ismember(selectedClassicMethods,jointMethods))
    if ~isfield(cfg,'alignment') || ~isstruct(cfg.alignment) || ~isscalar(cfg.alignment) || ...
            ~all(isfield(cfg.alignment,{'feedbackMinScore','feedbackSimilarity','fallbackToNominal'})) || ...
            ~islogical(cfg.alignment.fallbackToNominal) || ~isscalar(cfg.alignment.fallbackToNominal)
        experimentError('联合对准需配置导频分数、导向相似度和逻辑型回退开关。');
    end
    if any(selectedClassicMethods==jointMethods(2))
        if ~isfield(cfg.alignment,'feedbackMergeDistance')
            experimentError('单周期反馈需要全域候选去重距离。');
        end
        validatePositiveFiniteScalar(cfg.alignment.feedbackMergeDistance,'alignment.feedbackMergeDistance');
    end
    validateUnitIntervalScalar(cfg.alignment.feedbackMinScore,'alignment.feedbackMinScore',true);
    validateUnitIntervalScalar(cfg.alignment.feedbackSimilarity,'alignment.feedbackSimilarity',false);
end
newMethods=["incm_capon_point","incm_urglq","incm_covfit_refined_temporal","incm_covfit_refined_temporal_capon", ...
    "incm_covfit_refined_temporal_hybrid", ...
    "incm_covfit_refined_temporal_capon_base","incm_covfit_refined_temporal_pure_subspace"];
if any(ismember(selectedClassicMethods,newMethods(1:2))) && ...
        ~all(isfield(cfg.incm,{'caponCandidates','localCovfit'}))
    experimentError('新增Capon方法需要caponCandidates配置及共用候选/噪声前端配置。');
end
if any(selectedClassicMethods=="incm_covfit_refined_temporal_pure_subspace") && ...
        min(cfg.array.Nx,cfg.array.Ny)<2
    experimentError('二维纯子空间时序CovFit仅支持UPA。');
end
fields=[{"caponPoint","urglq"},repmat({"temporalCovfit"},1,numel(newMethods)-2)];
for index=1:numel(newMethods)
    if any(selectedClassicMethods==newMethods(index)) && ~isfield(cfg.incm,fields{index})
        experimentError('所选新增方法缺少相应incm参数。');
    end
end
snapshotMethods = reshape(cfg.experiments.classicSnapshotMethodNames, 1, []);
if ~isstring(cfg.experiments.classicSnapshotMethodNames) || ...
        isempty(snapshotMethods) || any(strlength(snapshotMethods) == 0) || ...
        numel(unique(snapshotMethods)) ~= numel(snapshotMethods) || ...
        any(~ismember(snapshotMethods, allowedClassicMethods))
    experimentError(['experiments.classicSnapshotMethodNames必须是' ...
        '支持的经典方法组成的非空、无重复字符串数组。']);
end

periodFields = {'modelValidation', 'jitterSweep', 'snapshotSweep', ...
    'dynamicStability', 'ablation'};
% 旧MAT配置没有实验8字段时仍可重放实验6/7；新配置必须完整提供实验8。
snrFields={'snrSweepDb','classicSnrSnapshotCount','classicSnrJitterStdDeg','classicSnrMethodNames'};
hasSnr=any(isfield(cfg.experiments,snrFields)) || ...
    (isstruct(cfg.experiments.periodCounts) && isfield(cfg.experiments.periodCounts,'snrSweep'));
if hasSnr
    if ~all(isfield(cfg.experiments,snrFields))
        experimentError('实验8配置不完整，请使用当前config.m生成配置。');
    end
    validateFiniteVector(cfg.experiments.snrSweepDb, [], 'experiments.snrSweepDb');
    validatePositiveInteger(cfg.experiments.classicSnrSnapshotCount, 'experiments.classicSnrSnapshotCount');
    validateFiniteVector(cfg.experiments.classicSnrJitterStdDeg, 3, 'experiments.classicSnrJitterStdDeg');
    if any(cfg.experiments.classicSnrJitterStdDeg<0)
        experimentError('实验8的三轴姿态RMS必须非负。');
    end
    snrMethods=reshape(cfg.experiments.classicSnrMethodNames,1,[]);
    if ~isstring(snrMethods) || isempty(snrMethods) || ...
            numel(unique(snrMethods))~=numel(snrMethods) || ...
            any(~ismember(snrMethods,allowedClassicMethods))
        experimentError('classicSnrMethodNames必须为支持的经典方法的非空、无重复字符串数组。');
    end
    periodFields{end+1}='snrSweep';
end
if ~isstruct(cfg.experiments.periodCounts) || ...
        ~all(isfield(cfg.experiments.periodCounts, periodFields))
    experimentError('experiments.periodCounts is incomplete.');
end

for index = 1:numel(periodFields)
    value = cfg.experiments.periodCounts.(periodFields{index});
    if ~isscalar(value) || ~isnumeric(value) || ~isfinite(value) || ...
            value <= 0 || value ~= floor(value) || value > cfg.timeline.K
        experimentError('Every experiment period count must be a positive integer no larger than K.');
    end
end
if ~isscalar(cfg.experiments.bootstrapReplicates) || ...
        ~isfinite(cfg.experiments.bootstrapReplicates) || ...
        cfg.experiments.bootstrapReplicates <= 0 || ...
        cfg.experiments.bootstrapReplicates ~= floor(cfg.experiments.bootstrapReplicates)
    experimentError('Experiment replicate counts must be positive integers.');
end
if ~isscalar(cfg.experiments.outageThresholdDb) || ...
        ~isfinite(cfg.experiments.outageThresholdDb)
    experimentError('The outage threshold must be a finite dB scalar.');
end
if ~isscalar(cfg.experiments.oracleTolerance) || ...
        ~isfinite(cfg.experiments.oracleTolerance) || ...
        cfg.experiments.oracleTolerance < 0
    experimentError('The Oracle comparison tolerance must be nonnegative and finite.');
end
aggregation = cfg.experiments.aggregation;
if ~isstruct(aggregation) || ~all(isfield(aggregation, ...
        {'medianQuantile', 'lowQuantile', 'confidenceQuantiles', 'runtimeQuantile'})) || ...
        aggregation.medianQuantile ~= 0.5 || ...
        ~isscalar(aggregation.lowQuantile) || aggregation.lowQuantile <= 0 || ...
        aggregation.lowQuantile >= aggregation.medianQuantile || ...
        ~isnumeric(aggregation.confidenceQuantiles) || ...
        ~isequal(size(aggregation.confidenceQuantiles), [1, 2]) || ...
        any(~isfinite(aggregation.confidenceQuantiles)) || ...
        aggregation.confidenceQuantiles(1) <= 0 || ...
        aggregation.confidenceQuantiles(2) >= 1 || ...
        aggregation.confidenceQuantiles(1) >= aggregation.confidenceQuantiles(2) || ...
        ~isscalar(aggregation.runtimeQuantile) || ...
        aggregation.runtimeQuantile <= 0 || aggregation.runtimeQuantile >= 1
    experimentError('Experiment aggregation controls are invalid.');
end

substreams = cfg.experiments.substreams;
substreamFields = {'experimentStride', 'pointStride', 'trialStride', ...
    'scenarioOffset', 'snapshotOffset', 'bootstrapOffset'};
if ~isstruct(substreams) || ~all(isfield(substreams, substreamFields))
    experimentError('The substream allocation scheme is incomplete.');
end
for index = 1:numel(substreamFields)
    value = substreams.(substreamFields{index});
    if ~isscalar(value) || ~isnumeric(value) || ~isfinite(value) || ...
            value <= 0 || value ~= floor(value)
        experimentError('Substream controls must be positive integers.');
    end
end
maximumExperimentPeriods = max(structfun(@double, cfg.experiments.periodCounts));
maximumScanPoints=max(numel(cfg.experiments.jitterSweepDeg),numel(cfg.experiments.snapshotSweep));
if hasSnr
    maximumScanPoints=max(maximumScanPoints,numel(cfg.experiments.snrSweepDb));
end
if substreams.snapshotOffset <= substreams.scenarioOffset || ...
        substreams.bootstrapOffset <= substreams.snapshotOffset + maximumExperimentPeriods || ...
        substreams.trialStride <= substreams.bootstrapOffset || ...
        substreams.pointStride <= cfg.monteCarlo.nTrials * substreams.trialStride || ...
        substreams.experimentStride <= ...
            maximumScanPoints * substreams.pointStride
    experimentError('Substream strides do not isolate experiments, points, trials, and periods.');
end
if ~isstring(cfg.experiments.codeVersion) || ~isscalar(cfg.experiments.codeVersion) || ...
        strlength(cfg.experiments.codeVersion) == 0
    experimentError('The host-independent code version identifier is required.');
end
if ~islogical(cfg.plot.visible) || ~isscalar(cfg.plot.visible) || ...
        ~islogical(cfg.plot.closeAfterExport) || ...
        ~isscalar(cfg.plot.closeAfterExport) || ...
        ~islogical(cfg.plot.saveFigures) || ~isscalar(cfg.plot.saveFigures) || ...
        ~cfg.plot.saveFigures || ...
        ~isstring(cfg.plot.formats) || ...
        ~isequal(reshape(cfg.plot.formats, 1, []), ["fig", "pdf", "png"])
    experimentError('Plot switches and formats are invalid.');
end
positivePlotFields = {'resolutionDpi', 'lineWidth', 'markerSize', ...
    'fontSize', 'maxTraceTrials'};
for index = 1:numel(positivePlotFields)
    value = cfg.plot.(positivePlotFields{index});
    if ~isscalar(value) || ~isnumeric(value) || ~isfinite(value) || value <= 0
        experimentError('Plot numeric controls must be positive finite scalars.');
    end
end
if cfg.plot.maxTraceTrials ~= floor(cfg.plot.maxTraceTrials) || ...
        ~isnumeric(cfg.plot.figurePosition) || numel(cfg.plot.figurePosition) ~= 4 || ...
        any(~isfinite(cfg.plot.figurePosition)) || any(cfg.plot.figurePosition(3:4) <= 0)
    experimentError('Plot trace count or figure position is invalid.');
end
if ~isfield(cfg.output, 'overwrite') || ~islogical(cfg.output.overwrite) || ...
        ~isscalar(cfg.output.overwrite)
    experimentError('output.overwrite must be a logical scalar.');
end
end

function validateClassicTuning(tuning)
%VALIDATECLASSICTUNING 校验经典方法参数筛选的候选范围和评分合同。
required = {'snapshotCounts', 'scoreRule', 'targetMinimumMedianSinrDb', ...
    'dlLoadingCandidates', 'espDimensionCandidates', ...
    'wcoDesignJitterStdDegCandidates', ...
    'staticSpectrumLoadingCandidates', ...
    'staticExclusionHalfWidthDegCandidates', 'staticShrinkageCandidates'};
if ~isstruct(tuning) || ~all(isfield(tuning, required))
    experimentError('experiments.classicTuning is incomplete.');
end
validatePositiveIntegerCandidates(tuning.snapshotCounts, ...
    'classicTuning.snapshotCounts');
if ~isstring(tuning.scoreRule) || ~isscalar(tuning.scoreRule) || ...
        tuning.scoreRule ~= "minimum-point-median"
    experimentError(['classicTuning.scoreRule must be ' ...
        '"minimum-point-median".']);
end
if ~isnumeric(tuning.targetMinimumMedianSinrDb) || ...
        ~isscalar(tuning.targetMinimumMedianSinrDb) || ...
        ~isfinite(tuning.targetMinimumMedianSinrDb)
    experimentError('classicTuning.targetMinimumMedianSinrDb must be finite.');
end
validateNonnegativeCandidates(tuning.dlLoadingCandidates, ...
    'classicTuning.dlLoadingCandidates', inf);
validatePositiveIntegerCandidates(tuning.espDimensionCandidates, ...
    'classicTuning.espDimensionCandidates');
% ESP运行时会把配置维数截断到当前M，因此同一候选表可复用于尺寸压力
% 测试和不同矩形阵列；这里不应把大于M但可安全截断的候选判为非法。
validateNonnegativeCandidates(tuning.wcoDesignJitterStdDegCandidates, ...
    'classicTuning.wcoDesignJitterStdDegCandidates', inf);
validateNonnegativeCandidates(tuning.staticSpectrumLoadingCandidates, ...
    'classicTuning.staticSpectrumLoadingCandidates', inf);
validateNonnegativeCandidates(tuning.staticExclusionHalfWidthDegCandidates, ...
    'classicTuning.staticExclusionHalfWidthDegCandidates', 90);
validateNonnegativeCandidates(tuning.staticShrinkageCandidates, ...
    'classicTuning.staticShrinkageCandidates', 1);
end

function validatePositiveIntegerCandidates(values, name)
%VALIDATEPOSITIVEINTEGERCANDIDATES 校验非空、唯一的正整数候选向量。
if ~isnumeric(values) || ~isvector(values) || isempty(values) || ...
        any(~isfinite(values)) || any(values <= 0) || ...
        any(values ~= floor(values)) || numel(unique(values)) ~= numel(values)
    experimentError('%s must contain unique positive integers.', name);
end
end

function validateNonnegativeCandidates(values, name, exclusiveUpperBound)
%VALIDATENONNEGATIVECANDIDATES 校验非空、唯一的有限非负候选向量。
if ~isnumeric(values) || ~isvector(values) || isempty(values) || ...
        any(~isfinite(values)) || any(values < 0) || ...
        any(values >= exclusiveUpperBound) || ...
        numel(unique(values)) ~= numel(values)
    experimentError('%s contains invalid candidates.', name);
end
end

function experimentError(messageText, varargin)
%EXPERIMENTERROR 统一抛出实验配置错误，并允许格式化字段名称。
error('uav:config:InvalidExperimentParameter', messageText, varargin{:});
end

function validateAblationSwitches(ablation)
required = {'temporalContinuity', 'alignment', 'adaptiveQuadrature', ...
    'structureEnhancement', 'pilotProjection'};
if ~isstruct(ablation) || ~all(isfield(ablation, required))
    error('uav:config:InvalidAlgorithmParameter', ...
        'incm.ablation must provide every Task 4 switch.');
end
for index = 1:numel(required)
    value = ablation.(required{index});
    if ~islogical(value) || ~isscalar(value)
        error('uav:config:InvalidAlgorithmParameter', ...
            'incm.ablation.%s must be a logical scalar.', required{index});
    end
end
end

function validateUnitIntervalScalar(value, name, allowZero)
validateAlgorithmFiniteScalar(value, name);
if value > 1 || (allowZero && value < 0) || (~allowZero && value <= 0)
    error('uav:config:InvalidAlgorithmParameter', ...
        '%s must lie in the configured unit interval.', name);
end
end

function validateAlgorithmIntegerVector(value, expectedLength, name, positive)
if ~isnumeric(value) || ~isvector(value) || numel(value) ~= expectedLength || ...
        any(~isfinite(value)) || any(value ~= floor(value)) || ...
        (positive && any(value <= 0)) || (~positive && any(value < 0))
    error('uav:config:InvalidAlgorithmParameter', ...
        '%s must be an integer vector with the configured sign.', name);
end
end

function validateAlgorithmIntegerScalar(value, name, positive)
if ~isscalar(value) || ~isnumeric(value) || ~isfinite(value) || ...
        value ~= floor(value) || (positive && value <= 0) || (~positive && value < 0)
    error('uav:config:InvalidAlgorithmParameter', ...
        '%s must be an integer with the configured sign.', name);
end
end

function validateNonnegativeFiniteScalar(value, name)
validateAlgorithmFiniteScalar(value, name);
if value < 0
    error('uav:config:InvalidAlgorithmParameter', '%s must be nonnegative.', name);
end
end

function validatePositiveFiniteScalar(value, name)
validateAlgorithmFiniteScalar(value, name);
if value <= 0
    error('uav:config:InvalidAlgorithmParameter', '%s must be positive.', name);
end
end

function validateAlgorithmFiniteScalar(value, name)
if ~isscalar(value) || ~isfinite(value)
    error('uav:config:InvalidAlgorithmParameter', ...
        '%s must be a finite scalar.', name);
end
end

function validateDirections(azElDeg, sourceName,useUlaAzimuth)
if ~isnumeric(azElDeg) || size(azElDeg, 2) ~= 2 || any(~isfinite(azElDeg), 'all')
    error('uav:config:InvalidDirection', '%s directions must be finite azimuth/elevation pairs.', sourceName);
end
if useUlaAzimuth
    if any(abs(azElDeg(:,1))>90)
        error('uav:config:InvalidDirection','ULA方位角必须位于[-90,90]度；高度角不参与模型。');
    end
    return;
end
elevationDeg = azElDeg(:, 2);
if any(elevationDeg < -90 | elevationDeg >= 0)
    error('uav:config:SourceNotLowerHemisphere', ...
        '%s elevations must be in the visible lower hemisphere [-90, 0).', sourceName);
end
end

function vectors = azElToUnitVectors(azElDeg)
azimuthRad = deg2rad(azElDeg(:, 1));
elevationRad = deg2rad(azElDeg(:, 2));
vectors = [cos(elevationRad) .* cos(azimuthRad), ...
    cos(elevationRad) .* sin(azimuthRad), sin(elevationRad)].';
end

function R = rotationZYX(etaRad)
roll = etaRad(1);
pitch = etaRad(2);
yaw = etaRad(3);
Rx = [1, 0, 0; 0, cos(roll), -sin(roll); 0, sin(roll), cos(roll)];
Ry = [cos(pitch), 0, sin(pitch); 0, 1, 0; -sin(pitch), 0, cos(pitch)];
Rz = [cos(yaw), -sin(yaw), 0; sin(yaw), cos(yaw), 0; 0, 0, 1];
R = Rz * Ry * Rx;
end

function a = steeringReference(directionCosines, Nx, Ny, spacingOverLambda)
vx = exp(1i * 2 * pi * spacingOverLambda(1) * directionCosines(1, :) .* (0:Nx-1).');
vy = exp(1i * 2 * pi * spacingOverLambda(2) * directionCosines(2, :) .* (0:Ny-1).');
a = zeros(Nx * Ny, size(directionCosines, 2));
for index = 1:size(directionCosines, 2)
    a(:, index) = kron(vx(:, index), vy(:, index));
end
end
