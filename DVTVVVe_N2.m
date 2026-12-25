% function [Sor_DVTVeVV_N2, Sor_N, WAe_N2_DVe] = DVTVVVe_N2(Ttr,Tv,Te, ...
%                             N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe, ... % database
%                             E_vib_N2, par_vib_N2, Num_N2vib, h0Sp, ...% reactants
%                             E_elc_N,  par_elc_N,  Num_Nelc,  NumSp)                   % products
% 
%     NA=6.02214076e23;
%     cmntoJ=1.986e-23; % 1 cm-1
%     kb= 1.380649e-23; % J/K
%     %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     %%%%%%%%%%%%%%%%%%%%%%% VT N2(X,v) + N2 → N + N +N2 %%%%%%%%%%%%%%%
%     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     % 2022 Fangman cm3/s
%     N2_N2_VT_DR=N2_N2_VT_DR.*1e-6; % cm3/s convert to m3/(s)
%     row=floor(Ttr/100);
%     N2_N2_DVT=N2_N2_VT_DR(:,:,row)+(N2_N2_VT_DR(:,:,row+1)-N2_N2_VT_DR(:,:,row)).*(Ttr/100-row);
%     Sor_N2_N2=zeros(length(E_vib_N2),1);
%     Sor_N=zeros(length(E_elc_N),1);
%     rows=length(E_vib_N2)+1;
% 
%     for i=1: length(E_vib_N2)
%         react  =[par_vib_N2    E_vib_N2(i,1) 1];
%         product=[par_elc_N(1)  E_elc_N(1,1) 2];
%         kback=N2_N2_DVT(i,rows)/Keq_DB(Ttr,react,product);  
% 
% %         kback=N2_N2_DVT(rows,i)*1e6; % something wrong in the backward rate? 1e6?
%         Sor_N2_N2(i)=Sor_N2_N2(i)+(kback*Num_Nelc(1)*Num_Nelc(1)-N2_N2_DVT(i,rows)*Num_N2vib(i))*NumSp(1);
%     end
% 
%     %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     %%%%%%%%%%%%%%%%%%%%%%% VT N2(X,v) + N → N + N + N %%%%%%%%%%%%%%%%
%     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     % 2022 Fangman cm3/s
%     N2_N_VT_DR=N2_N_VT_DR.*1e-6; % cm3/s convert to m3/(s)
%     N2_N_DVT=N2_N_VT_DR(:,:,row)+(N2_N_VT_DR(:,:,row+1)-N2_N_VT_DR(:,:,row))*(Ttr/100-row);
%     Sor_N2_N=zeros(length(E_vib_N2),1);
%     for i=1: length(E_vib_N2)
%         react  =[par_vib_N2    E_vib_N2(i,1) 1];
%         product=[par_elc_N(1)  E_elc_N(1,1) 2];
%         kback=N2_N_DVT(i,rows)/Keq_DB(Ttr,react,product);  
% %         kback=0;
% %         kback2=N2_N_DVT(rows,i)*1e6;
%         Sor_N2_N(i)=Sor_N2_N(i)+(kback*Num_Nelc(1)*Num_Nelc(1)-N2_N_DVT(i,rows)*Num_N2vib(i))*NumSp(2);
%     end
% 
%     %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     %%%%%%%%%%%%%%%%%%%%%%% VT N2(X,v) + e → N + N + e %%%%%%%%%%%%%%%%
%     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   
% 
%     Sor_N2_e=zeros(length(E_vib_N2),1);
%     row=floor(Te/100);
%     N2_e_DVe=N2_e_Ve_DVe(:,:,row)+(N2_e_Ve_DVe(:,:,row+1)-N2_e_Ve_DVe(:,:,row)).*(Te/100-row);
% 
% 
%     for i=1: length(E_vib_N2)
%         if N2_e_Ve_DVe(i,rows,row)==0||N2_e_Ve_DVe(i,rows,row+1)==0
%             N2_e_DVe(i,rows)=0;
%         else
%             continue;
%         end
%     end
% 
% %     Teprows=121; JL0=59; JL50=51; JL100=39; JL150=24;
%     for i=1: length(E_vib_N2)
% 
%         kf=N2_e_DVe(i,rows);
% 
%         react  =[par_vib_N2    E_vib_N2(i,1) 1];
%         product=[par_elc_N(1)  E_elc_N(1,1)  2];
%         kback=kf/Keq_DB(Te,react,product);  
% 
%         Sor_N2_e(i)=Sor_N2_e(i)+(kback*Num_Nelc(1)*Num_Nelc(1)-kf*Num_N2vib(i))*NumSp(5);
%     end
% 
% 
%     Sor_DVTVeVV_N2= Sor_N2_N2 + Sor_N2_N +Sor_N2_e;
%     Sor_N(1)=-2*(sum(Sor_N2_N2)+sum(Sor_N2_N)+sum(Sor_N2_e)); % formation of N(4S)
%     WAe_N2_DVe=-sum(Sor_N2_e)*(2*E_elc_N(1)) + sum(Sor_N2_e.*(E_vib_N2(:,1)));
% 
%     if abs(WAe_N2_DVe)>1000
%         a=1;
%     end
% end

% 
function [Sor_DVTVeVV_N2, Sor_N, WAe_N2_DVe] = DVTVVVe_N2( ...
    Ttr,Tv,Te, N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe, ...
    E_vib_N2, par_vib_N2, Num_N2vib, h0Sp, ...
    E_elc_N,  par_elc_N,  Num_Nelc,  NumSp)

    % ======= 常数 =======
    kb = 1.380649e-23;  % J/K
    NA = 6.02214076e23; %#ok<NASGU>
    cmntoJ = 1.986e-23; %#ok<NASGU>

    Nv = numel(E_vib_N2(:,1));
    rows = Nv + 1;

    % ======= 插值（沿第3维，以 100K 为间隔）=======
    rowT = max(1, min(size(N2_N2_VT_DR,3)-1, floor(Ttr/100)));
    fracT = Ttr/100 - rowT;

    Kf_N2N2 = (N2_N2_VT_DR(:,:,rowT) + fracT*(N2_N2_VT_DR(:,:,rowT+1) - N2_N2_VT_DR(:,:,rowT))) * 1e-6;
    Kf_N2N  = (N2_N_VT_DR(:,:,rowT)  + fracT*(N2_N_VT_DR(:,:,rowT+1)  - N2_N_VT_DR(:,:,rowT)))  * 1e-6;

    % 电子过程插值
    rowE = max(1, min(size(N2_e_Ve_DVe,3)-1, floor(Te/100)));
    fracE = Te/100 - rowE;
    Kf_e = N2_e_Ve_DVe(:,:,rowE) + fracE*(N2_e_Ve_DVe(:,:,rowE+1) - N2_e_Ve_DVe(:,:,rowE));

    % ======= 向量准备 =======
    Ev = E_vib_N2(:,1);           % 各振动态能量 (J/粒子)
    Ee = E_elc_N(1,1);            % 基态电子能量 (J/粒子)
    n_vib = Num_N2vib(:);       % 振动分布
    n_N   = Num_Nelc(1);        % 原子态 N(4S) 数密度
    Sor_N=zeros(length(E_elc_N),1);

    % === 向量化 Keq_DB 内联 ===
    % react=[par_vib_N2, Ev(i), 1]; product=[par_elc_N(1), Ee, 2];
    % Keq = (par_elc_N(1)^2 / par_vib_N2) * exp(-(2*Ee - Ev(i))/(kb*T));
    par_ratio = (par_elc_N(1)^2 / par_vib_N2);

    % --- N2–N2 解离 ---
    Keq_N2N2 = par_ratio * exp(-(2*Ee - Ev)/(kb*Ttr));
    kf = Kf_N2N2(1:Nv, rows);             % 正向速率（N2(X,v)+N2→N+N+N2）
    kback = kf ./ Keq_N2N2;              % 反向速率

    Sor_N2_N2 = (kback*n_N^2 - kf.*n_vib) * NumSp(1);

    % --- N2–N 解离 ---
    Keq_N2N = par_ratio * exp(-(2*Ee - Ev)/(kb*Ttr));
    kf = Kf_N2N(1:Nv, rows);
    kback = kf ./ Keq_N2N;

    Sor_N2_N = (kback*n_N^2 - kf.*n_vib) * NumSp(2);
    % --- e–N2 解离 ---
    % Do not zero an entire interpolation interval when only one endpoint is
    % zero.  That old mask switched channels discontinuously at every 100 K
    % table boundary (four channels jumped on at Te=600 K in this case),
    % producing the abrupt stiffness increase and artificial Te plateau.
    % The already-computed linear interpolation makes such channels ramp
    % continuously from/to zero and is the physically/numerically consistent
    % value to use.

    Keq_N2e = par_ratio * exp(-(2*Ee - Ev)/(kb*Te));
    kf = Kf_e(1:Nv, rows);
    kback = kf ./ Keq_N2e;

    Sor_N2_e = (kback*n_N^2 - kf.*n_vib) * NumSp(5);

    % ======= 汇总 =======
    Sor_DVTVeVV_N2 = Sor_N2_N2 + Sor_N2_N + Sor_N2_e;
    Sor_N(1) = -2 * (sum(Sor_N2_N2) + sum(Sor_N2_N) + sum(Sor_N2_e));  % N(4S)生成

    WAe_N2_DVe = -sum(Sor_N2_e) * (2*Ee) + sum(Sor_N2_e .* Ev);
end
% 


