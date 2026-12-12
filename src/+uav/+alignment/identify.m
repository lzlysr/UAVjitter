function service=identify(obs,cfg,peaks)
%IDENTIFY 从当期全域局部峰中以导频确认服务方向，得分不足时默认回退。
% 复用加载 Capon 谱的全域局部峰。15% 门限只筛被动干扰，不能先删掉弱服务峰。
if isfield(obs,'truth') || ~isfield(obs,'pilot') || ~isfield(obs,'X') || ...
        isempty(obs.pilot) || numel(obs.pilot)~=size(obs.X,2)
    error('uav:alignment:InvalidObservation','联合对准需要剥离真值的快拍和等长导频。');
end
cfg=uav.spectrum.useUlaComparisonGrid(cfg);
grid=cfg.derived.spectrumGrid;
count=min([numel(peaks.indices),cfg.derived.M-1,cfg.incm.localCovfit.maximumCandidateCount]);
service=struct('candidateCount',count,'score',0,'confirmed',false,'fallback',true, ...
    'reference',cfg.derived.nominalSteeringReference,'direction',cfg.derived.nominalDirectionCosines(:,1));
if count==0, return; end
[~,order]=maxk(peaks.values,count);
cols=peaks.indices(order);
[index,scores]=uav.alignment.confirmPilot(grid.manifold(:,cols),obs.X,reshape(obs.pilot,1,[]));
service.score=scores(index);
service.confirmed=service.score>=cfg.alignment.feedbackMinScore;
% 关闭回退仅用于复现实验。即使关闭，未确认的峰也无权修改 INCM。
if service.confirmed || ~cfg.alignment.fallbackToNominal
    service.fallback=false;
    service.reference=grid.manifold(:,cols(index));
    service.direction=grid.directionCosines(:,cols(index));
end
end
