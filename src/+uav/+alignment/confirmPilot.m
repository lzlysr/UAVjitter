function [index,score] = confirmPilot(A,X,p)
%CONFIRMPILOT 分离候选方向的训练片段，再按归一化相关程度确认服务基站。
%   只接收已知的 T 列数据，A 是 M×Q 的当前候选流形。伪逆保留最小范数解，
%   相邻方向接近时可能放大噪声。零能量行不计分，分数相同保留谱序靠前者。
S = pinv(A)*X;
den = sum(abs(S).^2,2)*sum(abs(p).^2);
score = abs(S*p').^2 ./ max(den,realmin);
[~,index] = max(score);
end
