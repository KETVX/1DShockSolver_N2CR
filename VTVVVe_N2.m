% function [VTVeVV_N2,WAe_VTVe]=VTVVVe_N2(Ttr,Tv,Te, ...
%         N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe, ...
%         E_vib_N2,par_vib_N2,num_N2vib,numSp)
%     WAe_VTVe=0;
%     NA=6.02214076e23;
%     kb= 1.380649e-23; % J⋅K^−1
%     %% %%%%%%%%%%%%%%%%%%%% N2-N2 %%%%%%%%%%%%%%%%%%%%%%%%
%     % 2022 Fangman cm3/s
%     N2_N2_VT_DR=N2_N2_VT_DR*1e-6; % cm3/s convert to m3/(s) 
%     row=floor(Ttr/100);
%     N2_N2_VT=N2_N2_VT_DR(:,:,row)+(N2_N2_VT_DR(:,:,row+1)-N2_N2_VT_DR(:,:,row)).*(Ttr/100-row);
%     SorVT_N2_N2=zeros(length(E_vib_N2),1,'double');
% 
%     for i=1: length(E_vib_N2)
%         for j=1: i-1
%             if N2_N2_VT(i,j)==0
%                 continue;
%             else % for N2(i) → N2(j) 
% %                 react  =[par_vib_N2 E_vib_N2(i) 1];
% %                 product=[par_vib_N2 E_vib_N2(j) 1];
% %                 kback2=N2_N2_VT(i,j)/Keq_DB(Ttr,react,product);
% 
%                 kback=N2_N2_VT(j,i);
%                 change=(kback*num_N2vib(j)-N2_N2_VT(i,j)*num_N2vib(i))*numSp(1);
%                 SorVT_N2_N2(i)=SorVT_N2_N2(i)+change;
%                 SorVT_N2_N2(j)=SorVT_N2_N2(j)-change;
%             end
%         end
%     end
% 
%     %% %%%%%%%%%%%%%%%%%%%%%% N2-N %%%%%%%%%%%%%%%%%%%%%%%%%%
%     % 2022 Fangman cm3/s
%     N2_N_VT_DR=N2_N_VT_DR*1e-6; % cm3/s convert to m3/(s) 
%     N2_N_VT=N2_N_VT_DR(:,:,row)+(N2_N_VT_DR(:,:,row+1)-N2_N_VT_DR(:,:,row)).*(Ttr/100-row);
%     SorVT_N2_N=zeros(length(E_vib_N2),1);
% 
%     for i=1: length(E_vib_N2)
%         for j=1: i-1
%             if N2_N_VT(i,j)==0
%                 continue;
%             else
% %                 react  =[par_vib_N2 h0Sp(1)+vib_lad_N2(i,1) 1];
% %                 product=[par_vib_N2 h0Sp(1)+vib_lad_N2(j,1) 1];
% %                 kback=N2_N_VT(i,j)/Keq_DB(Ttr,react,product);
% 
%                 kback=N2_N_VT(j,i);
%                 change=(kback*num_N2vib(j)-N2_N_VT(i,j)*num_N2vib(i))*numSp(2);
%                 SorVT_N2_N(i)=SorVT_N2_N(i)+change;
%                 SorVT_N2_N(j)=SorVT_N2_N(j)-change;
%             end
%         end
%     end
% 
%     %% %%%%%%%%%%%%%%%%%%%%%% VV N2-N2 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     % 1996 Armenise cm3/s
%     % N2(v) + N2(w) → N2(v-1) + N2(w+1)
%     SorVV_N2_N2=zeros(length(E_vib_N2),1);
% %     for v=2: length(vib_lad_N2)
% %         if v==length(vib_lad_N2)
% %             m=v-1;
% %         else
% %             m=v;
% %         end
% %         for w= 1:m
% % %             deltavT=0.26679-6.99237e-5*Ttr+6.99237e-5*Ttr*Ttr;
% % %             R10=exp(-3.24093-14069597/power(Ttr,0.2));
% % %             kf=v*R10*exp(deltavT*(v-1))*1e-6;
% % %             kb=(w+1)*R10*exp(deltavT*w)*1e-6;
% %             deltaVV=6.8/sqrt(Ttr);
% %             kf=2.5e-14*v*w*power(Ttr/300,1.5)*exp(-deltaVV*abs(v-w))*...
% %             (1.5-0.5*exp(-deltaVV*abs(v-w)))*1e-6;
% %             Keq=par_vib_N2(w)/par_vib_N2(v)*exp(-(vib_lad_N2(w)-vib_lad_N2(v))/kb/Ttr);
% %             kback=kf/Keq;
% % 
% %             SorVV_N2_N2(v)=SorVV_N2_N2(v)+(kback*num_N2vib(v-1)*num_N2vib(w+1)-kf*num_N2vib(v)*num_N2vib(w));
% %         end
% %     end
% 
%     %% %%%%%%%%%%%%%%%%%%%%%% Ve N2_e %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %     format='Ttr=%10.4f    Te=%10.4f\n';
% %     fprintf(format,Ttr,Te);
%     % 2014 Laporta cm3/s
%     SorVe_N2_e=zeros(length(E_vib_N2),1);
%     row=floor(Te/100);
%     N2_e_Ve=N2_e_Ve_DVe(:,:,row)+(N2_e_Ve_DVe(:,:,row+1)-N2_e_Ve_DVe(:,:,row)).*(Te/100-row);
% 
% %     Teprows=121; JL0=59; JL50=51; JL100=39; 
% %     Tlist=N2_e_Ve(1:Teprows,5);
% %     [Trow,frac]=find(Te,Tlist);
%     for i=1: length(E_vib_N2)
%         for j=i: length(E_vib_N2)
%             if i==j
%                 continue;
%             else
% 
%             change=(N2_e_Ve(j,i)*num_N2vib(j)-N2_e_Ve(i,j)*num_N2vib(i))*numSp(5);
%             end
%             
%             SorVe_N2_e(i)=SorVe_N2_e(i)+change;
%             SorVe_N2_e(j)=SorVe_N2_e(j)-change;
%         end
%     end
%     
% 
%     %%%%%%%%%%%%%%%%%%%%%%%% total %%%%%%%%%%%%%%%%%%%%%%%%%%%%%  
%     VTVeVV_N2= SorVT_N2_N2 + SorVT_N2_N + SorVV_N2_N2 +SorVe_N2_e;
%     WAe_VTVe=sum(SorVe_N2_e.*(E_vib_N2(:,1)));
% end


function [VTVeVV_N2, WAe_VTVe] = VTVVVe_N2(Ttr,Tv,Te, ...
    N2_N2_VT_DR, N2_N_VT_DR, N2_e_Ve_DVe, ...
    E_vib_N2, par_vib_N2, num_N2vib, numSp)

    %#ok<*ASGLU> % par_vib_N2, Tv 未在该函数体使用，但保留以兼容接口

    % ------------ 基本准备 ------------
    Nv   = numel(E_vib_N2(:,1));              % 振动能级数
    n    = num_N2vib(:);                 % 列向量，能级占据数
    evec = E_vib_N2(:,1);                  % 列向量，能级能量（本函数只用于能量权重）
    oneL = tril(true(Nv), -1);           % 下三角（i>j）
    oneU = triu(true(Nv),  1);           % 上三角（i<j）

    % --- 线性插值 (沿第3维，以 100 K 为间隔) ---
    % 为安全起见做边界夹取（避免 row+1 越界）
    rowT = max(1, min(size(N2_N2_VT_DR,3)-1, floor(Ttr/100)));
    fracT = Ttr/100 - rowT;

    K_N2N2 = N2_N2_VT_DR(1:55,1:55,rowT) + fracT*(N2_N2_VT_DR(1:55,1:55,rowT+1) - N2_N2_VT_DR(1:55,1:55,rowT));
    K_N2N  = N2_N_VT_DR(1:55,1:55,rowT)  + fracT*(N2_N_VT_DR(1:55,1:55,rowT+1)  - N2_N_VT_DR(1:55,1:55,rowT));

    % 单位 cm^3/s -> m^3/s
    K_N2N2 = K_N2N2 * 1e-6;
    K_N2N  = K_N2N  * 1e-6;

    % 电子温度插值
    rowE = max(1, min(size(N2_e_Ve_DVe,3)-1, floor(Te/100)));
    fracE = Te/100 - rowE;
    K_e   = N2_e_Ve_DVe(1:55,1:55,rowE) + fracE*(N2_e_Ve_DVe(1:55,1:55,rowE+1) - N2_e_Ve_DVe(1:55,1:55,rowE));

    % ------------ N2–N2：VT 过程（只计 i>j 的有向对）------------
    % change(i,j) = (K(j,i)*n(j) - K(i,j)*n(i)) * numSp(1), 仅对 i>j
    T1 = K_N2N2.' .* n.';     % (j,i)元素乘 n(j)，得到矩阵 T1(i,j)=K(j,i)*n(j)
    T2 = K_N2N2  .* n;        % (i,j)元素乘 n(i)，得到矩阵 T2(i,j)=K(i,j)*n(i)
    M  = (T1 - T2) .* oneL;   % 仅保留下三角（i>j）
    % 对每一对(i,j)：i 累加 +change，j 累加 -change
    SorVT_N2_N2 = numSp(1) * ( sum(M,2) - sum(M,1).' );

    % ------------ N2–N：VT 过程（同上）------------
    T1 = K_N2N.' .* n.';      % K_N2N(j,i)*n(j)
    T2 = K_N2N   .* n;        % K_N2N(i,j)*n(i)
    M  = (T1 - T2) .* oneL;   % 仅 i>j
    SorVT_N2_N = numSp(2) * ( sum(M,2) - sum(M,1).' );

    % ------------ e–N2：V–e 过程（原代码按 i<j 累加一次）------------
    % 原 for 循环是 i=1..Nv, j=i..Nv, 跳过 i==j -> 即仅 i<j 成对一次
    % change(i,j) = (K(j,i)*n(j) - K(i,j)*n(i)) * numSp(5), 对 i<j
    T1 = K_e.' .* n.';        % K_e(j,i)*n(j)
    T2 = K_e   .* n;          % K_e(i,j)*n(i)
    M  = (T1 - T2) .* oneU;   % 仅上三角（i<j）
    SorVe_N2_e = numSp(5) * ( sum(M,2) - sum(M,1).' );

    % ------------ 总源项与能量交换 ------------
    VTVeVV_N2 = SorVT_N2_N2 + SorVT_N2_N + SorVe_N2_e; % + SorVV_N2_N2（该块在原函数已注释）
    WAe_VTVe  = dot(SorVe_N2_e, evec);                 % 只计 e–N2 对应的能量交换

end
