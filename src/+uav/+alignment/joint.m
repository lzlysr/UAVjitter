function [R,d] = joint(Rx,cfg,R,passive,withFeedback,service)
%JOINT 用本期导频确认全域峰身份，按需仅对本期的干扰协方差做一次重拟合。
%   两个版本共享同一被动解和导频判决。输入的 service 可在同一周期复用，
%   不写入干扰轨迹。调用者用 d.alignment.reference 求标准 MVDR 权值。
d=passive;
d.alignment=service;
d.alignment.feedbackApplied=false;
d.alignment.removed=0;
d.alignment.restored=0;
if ~withFeedback || ~service.confirmed
    return
end

% 服务峰身份已经确定。删掉原干扰组中与它过于相似的列，并同步删除历史项。
M=cfg.derived.M;
b=service.reference;
nodes=passive.interfererCandidateNodes;
n=size(nodes,1);
V=passive.candidateManifold(:,end-n+1:end);
history=zeros(n,2);
if passive.temporalApplied
    history=[double(passive.temporalMatched),passive.transportedPowers];
end
drop=abs(b'*V/M).^2>=cfg.alignment.feedbackSimilarity;
V(:,drop)=[];
nodes(drop,:)=[];
history(drop,:)=[];
d.alignment.removed=nnz(drop);

% 只恢复被动时序分支已经细化、且不同于服务峰和现有干扰的候选。
% 新恢复的方向本期没有可靠历史功率，不给它施加连续性惩罚。
if isfield(passive,'proposedCandidateNodes') && ~isempty(passive.proposedCandidateNodes)
    proposed=passive.proposedCandidateNodes;
    candidates=uav.array.steeringUPA(proposed.',cfg.array.Nx,cfg.array.Ny,cfg.array.spacingOverLambda);
    for g=1:size(candidates,2)
        if size(V,2)>=cfg.incm.localCovfit.maximumCandidateCount, break; end
        v=candidates(:,g);
        if all(abs(v'*[b,V]/M).^2<cfg.alignment.feedbackSimilarity)
            V(:,end+1)=v; %#ok<AGROW>
            nodes(end+1,:)=proposed(g,:); %#ok<AGROW>
            history(end+1,:)=[0 0]; %#ok<AGROW>
            d.alignment.restored=d.alignment.restored+1;
        end
    end
end

% 让服务峰参与拟合以解释接收功率，但剔除第一项后才合成 INCM。
A=[b,V];
lambda=cfg.incm.localCovfit.fitRegularization;
penalty=M^2*cfg.incm.temporalCovfit.powerContinuityWeight*[0;history(:,1)];
prior=[0;history(:,2)];
[p,fit]=uav.incm.fitNonnegativePowers(Rx,A,passive.noisePower,lambda,penalty,prior);
kkt=uav.incm.nonnegativeFitKkt(Rx,A,passive.noisePower,p,lambda,penalty,prior);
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
d.temporalMatched=logical(history(:,1));
d.transportedPowers=history(:,2);
end
