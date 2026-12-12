function [A, desiredCount, nodes, diagnostics, peaks] = localPeakCandidates(Rx, original, cfg, fullVisibleDomain)
%LOCALPEAKCANDIDATES 提取干扰局部极大值，而不是最强相邻网格单元。
%   期望字典沿用原CovFit。可选第五项保存分区和门限筛选之前的全域局部峰。
%   不使用真实干扰数或方向；阈值、上限、加载沿用原配置。
if nargin < 4, fullVisibleDomain = false; end
local = cfg;
local.spectrum.diagonalLoading=cfg.incm.staticCovfit.loadingRatio;
local.spectrum.peakThresholdRatio=cfg.incm.staticCovfit.peakThresholdRatio;
local.spectrum.peakNmsRadiusBins=cfg.incm.staticCovfit.peakNmsRadiusBins;
[power,s] = uav.spectrum.loadedCapon(Rx,local);
map=power; map(~s.visibleMask)=-Inf;
isPeak=s.visibleMask;
% UPA比较八邻域；ULA是单行谱，非空邻域仅剩左右两点。均不循环回绕。
for dr=-1:1
    for dc=-1:1
        if dr==0 && dc==0,continue;end
        neighbor=-inf(size(map));
        rows=max(1,1+dr):min(size(map,1),size(map,1)+dr);
        cols=max(1,1+dc):min(size(map,2),size(map,2)+dc);
        neighbor(rows,cols)=map(rows-dr,cols-dc);
        isPeak=isPeak & map>=neighbor;
    end
end
if nargout >= 5
    visible=cfg.derived.spectrumGrid.visibleLinearIndices;
    peaks.indices=find(isPeak(visible));
    peaks.values=power(visible(peaks.indices));
end
if ~fullVisibleDomain
    allNodes=[s.xiX(:),s.xiY(:)];
    outside=reshape(uav.spectrum.admissibleDirections(allNodes,cfg),size(map));
    isPeak = isPeak & outside;
end
[interferers,selection] = uav.spectrum.selectPeaks(power,s,isPeak,local);
cap=min(cfg.incm.staticCovfit.maximumCandidateCount,cfg.derived.M-1);
interferers=interferers(1:min(size(interferers,1),cap),:);
desired=original.desiredCandidateNodes;
nodes=[desired;interferers]; desiredCount=size(desired,1);
A=uav.array.steeringUPA(nodes.',cfg.array.Nx,cfg.array.Ny,cfg.array.spacingOverLambda);
diagnostics=struct('selection',selection,'interfererCount',size(interferers,1),'usedTruth',false);
end
