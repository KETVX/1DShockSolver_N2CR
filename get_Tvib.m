% function Tvib=get_Tvib(Mol_N2vib,vib_lad_N2,Tvib)
%     NA=6.02214076e23; kb=1.3806488e-23;% J/K
%     
%     vib_lad_N2(:,1)=vib_lad_N2*(1/NA);
%     ev_avg=sum(Mol_N2vib.*vib_lad_N2)./sum(Mol_N2vib);
%     
% %     Tvib=500;
%     ev_Tv=sum(vib_lad_N2.*exp(-(vib_lad_N2-vib_lad_N2(1))/kb/Tvib))/sum(exp(-vib_lad_N2/kb/Tvib));
% 
%     while abs(ev_avg-ev_Tv)/ev_avg>1e-10
%         error=ev_avg-ev_Tv;
%         Tvp=Tvib+Tvib*0.001;
%         ev_Tvp=sum(vib_lad_N2.*exp(-vib_lad_N2./kb/Tvp))/sum(exp(-vib_lad_N2/kb/Tvp));
%         errornew=ev_avg-ev_Tvp;
%         dedTv=(errornew-error)/(Tvib*0.001);
%         Tvib=Tvib-1e-2*error/dedTv;
%         ev_Tv=sum(vib_lad_N2.*exp(-vib_lad_N2./kb/Tvib))/sum(exp(-vib_lad_N2./kb/Tvib));
%         if Tvib>10000000
%             a=11;
%         end
%     end
%     
% end
% 
function Tvib = get_Tvib(Mol_N2vib, vib_lad_N2, Tvib)
    % 输入:
    %  Mol_N2vib : 各振动能级的数密度/占据数 (列向量或行向量均可)
    %  vib_lad_N2: 各振动能级能量，单位 J/mol 或 cm^-1（见下行转换）
    %  Tvib       : 初始猜测 (K)，可用上一步的结果当初值

    NA = 6.02214076e23;
    kB = 1.380649e-23;
    relTol=1e-10;
    
    % 列向量 + 单位转换到 J/particle
    w = Mol_N2vib(:);
    E = vib_lad_N2(:) / NA;            % 若已是 J/particle：改成  E = vib_lad_N2(:);

    % 目标平均能量（按给定权重）
    Ev_target = (w.' * E) / sum(w);

    % 数值稳定：能量平移 + 预缩放
    E0   = E(1);
    Es   = E - E0;
    Es_k = Es / kB;

    maxit = 50;

    for it = 1:maxit
        a  = exp(-Es_k / Tvib);
        Z  = sum(a);
        p  = a / Z;

        Ev    = p.' * E;                       % 当前平均能量
        VarE  = ((E - Ev).^2).' * p;           % 方差
        err   = Ev_target - Ev;                % 绝对误差
        rerr  = abs(err) / max(abs(Ev_target), eps);  % —— 相对误差判据 ——

        if rerr <= relTol
            break
        end

        % 解析导数 d<E>/dT = Var(E)/(kB*T^2)
        dEdT = VarE / (kB * Tvib^2);

        % 牛顿步（g(T)=Ev_target - Ev(T)）
        Tvib = Tvib + err / dEdT;

        % 保障：正且有限
        if ~(isfinite(Tvib)) || Tvib <= 0
            Tvib = max(1.0, abs(Tvib));
        end
    end

    if rerr > 1e-8
        fprintf('Tvib error\n');
    end

end

