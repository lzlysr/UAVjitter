function [nodes,powers] = fullCaponNodes(obs,noisePower,cfg,mergeDistance)
%FULLCAPONNODES 对可见域内的Capon局部峰做连续细化。
%   峰在区内还是区外均可先成为候选，由调用方用历史或当期导频判断身份。
%   不使用历史来约束本函数的峰值位置。
% 反馈版显式传入自身的当期去重距离，无需配置或读取时序状态。
if nargin<4, mergeDistance=cfg.incm.temporalCovfit.mergeDistance; end
cfg=uav.spectrum.useUlaComparisonGrid(cfg);
original = struct('desiredCandidateNodes',zeros(0,2));
[~,~,nodes] = uav.spectrum.localPeakCandidates(obs.Rx,original,cfg,true);
[A,nodes] = uav.spectrum.refineInterfererCandidates(obs,nodes,0,cfg,true);
% 不同网格峰可能收敛至同一位置，保留原谱值排序更靠前的一项。
keep = false(size(nodes,1),1);
for index = 1:size(nodes,1)
    keep(index) = all(vecnorm(nodes(keep,:)-nodes(index,:),2,2) > ...
        mergeDistance);
end
nodes = nodes(keep,:);
% 与既有全域候选对照保持同一病态字典检查，反馈无需使用粗功率。
powers = uav.spectrum.candidateAssociationPowers(A(:,keep),obs.Rx,noisePower);
if isempty(powers), nodes = zeros(0,2); end
end
