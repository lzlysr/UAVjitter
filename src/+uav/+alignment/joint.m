function [R,d] = joint(Rx,cfg,R,passive,withFeedback,service)
%JOINT 用本期导频确认全域峰身份，按需仅对本期的干扰协方差做一次重拟合。
%   两个版本共享同一单周期细化解和导频判决。输入的 service 可在同一周期复用，
%   不写入干扰轨迹。调用者用 d.alignment.reference 求标准 MVDR 权值。
d=passive;
d.alignment=service;
d.alignment.feedbackApplied=false;
d.alignment.removed=0;
d.alignment.restored=0;
if ~withFeedback || ~service.confirmed
    return
end

% 以单周期细化字典为起点，删除与服务峰高度相似的干扰候选。
M=cfg.derived.M;
b=service.reference;
nodes=passive.interfererCandidateNodes;
n=size(nodes,1);
V=passive.candidateManifold(:,end-n+1:end);
drop=abs(b'*V/M).^2>=cfg.alignment.feedbackSimilarity;
V(:,drop)=[];
nodes(drop,:)=[];
d.alignment.removed=nnz(drop);

% 导频确认用筛选前的网格峰。恢复干扰另用当期全域峰，经门限筛选和连续细化，
% 从首周期就能补回被固定期望区挡住的干扰，不依赖任何上期轨迹或历史功率。
proposed=uav.spectrum.fullCaponNodes(struct('Rx',Rx),passive.noisePower,cfg, ...
    cfg.alignment.feedbackMergeDistance);
d.proposedCandidateNodes=proposed;
if ~isempty(proposed)
    candidates=uav.array.steeringUPA(proposed.',cfg.array.Nx,cfg.array.Ny,cfg.array.spacingOverLambda);
    for g=1:size(candidates,2)
        if size(V,2)>=cfg.incm.localCovfit.maximumCandidateCount, break; end
        v=candidates(:,g);
        if all(abs(v'*[b,V]/M).^2<cfg.alignment.feedbackSimilarity)
            V(:,end+1)=v; %#ok<AGROW>
            nodes(end+1,:)=proposed(g,:); %#ok<AGROW>
            d.alignment.restored=d.alignment.restored+1;
        end
    end
end

% 让服务峰参与拟合以解释接收功率，但剔除第一项后才合成 INCM。
A=[b,V];
lambda=cfg.incm.localCovfit.fitRegularization;
[p,fit]=uav.incm.fitNonnegativePowers(Rx,A,passive.noisePower,lambda);
kkt=uav.incm.nonnegativeFitKkt(Rx,A,passive.noisePower,p,lambda);
if ~(kkt<=cfg.incm.localCovfit.kktTolerance)
    error('uav:alignment:InvalidFit','反馈后的非负功率拟合未通过 KKT 检查。');
end
R=(V.*reshape(p(2:end),1,[]))*V'+passive.noisePower*eye(M);
R=(R+R')/2;
d.alignment.feedbackApplied=true;
d.candidateManifold=A;
d.desiredCandidateNodes=service.direction.';
d.interfererCandidateNodes=nodes;
d.fittedPowers=p;
d.desiredFittedPowers=p(1);
d.interfererFittedPowers=reshape(p(2:end),[],1);
d.fitDiagnostics=fit;
d.relativeKktResidual=kkt;
end
