function [Sor_Nelc,WAe_N_EE]=EE_N(Ttr,Tv,Te,N_e_EIE, ...
        E_elc_N,Num_Nelc,NumSp,massSp,h0, ...
        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp)

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%% N + N2 → N + N2 %%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N_N2=0;
    N_N2=[
            % 2018 Salmon 300K cm3/s
%             3  1  3e-17*1e-6    0    0     3;    
                
            % 2001 Capitelli 300K cm3/s
            2  1  6e-15*1e-6    0    0     3;
            3  1  2e-18*1e-6    0    0     3;
           ];

    [Sor_N_N2, ~]=Source_exc(N_N2,Ttr,Te,Ttr, ...
                     E_elc_N,par_elc_N,Num_Nelc,'N',h0,... % properties for (de)excitated species
                     0,0,0,...% properties for N2 VPR
                     NumSp(1),'N2'); % properties for the collisional species

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% N + N → N + N %%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    Sor_N_N=0; %not considered in Annaloro's thesis
    
    N_N=[
              % 2024 Buchowiecki cm3/s
%               1  2  6.4333e-13*1e-6        0       27154   2;
              % 2024 Wu cm3/s
              1  2  6.44e-13*1e-6     0       28800   2;
%               2  1  1.36e-14*1e-6     0.23    31.2    2;
% 
              2  3  7.52e-20*1e-6     1.78    16800   2;
%               3  2  3.91e-18*1e-6     1.43    4950    2;

%             % 2018 Salmon 300K cm3/s
%             1  1  3e-17*1e-6    0    0     3;
% 
            % 2001 Capitelli 300K cm3/s
%             3  2  1e-12*1e-6    0    0     5
            ];

    [Sor_N_N1, ~]=Source_exc(N_N,Ttr,Te,Ttr, ...
                     E_elc_N,par_elc_N,Num_Nelc,'N',h0,... % properties for (de)excitation species
                     0,0,0,...% properties for N2 VPR
                     NumSp(2),'N'); % properties for the collisional species

    Sor_N_N2nd=0;

    N_N=[    % 2024 Wu cm3/s second pathway
              2  3  4.73e-14*1e-6     0.35    13900   2
%               3  2  4.11e-14*1e-6     0.42    -59.0   2
        ];
    [Sor_N_N2nd, ~]=Source_exc(N_N,Ttr,Te,Ttr, ...
                     E_elc_N,par_elc_N,Num_Nelc,'N',h0,... % properties for (de)excitation species
                     0,0,0,...% properties for N2 VPR
                     NumSp(2),'N_2nd'); % properties for the collisional species

    Sor_N_N=Sor_N_N1+Sor_N_N2nd;

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% N + e → e + N %%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N_e=0;

    row=floor(Te/100);
    if row<1
        row=1;
    end
    N_e_exc=N_e_EIE(:,:,row)+(N_e_EIE(:,:,row+1)-N_e_EIE(:,:,row)).*(Te/100-row);
%     N_e_exc=N_e_exc./300;
    Sor_N_e=zeros(length(E_elc_N),1);

    for i=1: length(E_elc_N)
        for j=i: length(E_elc_N)
            if N_e_exc(i,j)==0
                continue;
            else
                change=(N_e_exc(j,i)*Num_Nelc(j)-N_e_exc(i,j)*Num_Nelc(i))*NumSp(5);
                Sor_N_e(i)=Sor_N_e(i)+change;
                Sor_N_e(j)=Sor_N_e(j)-change;
            end
        end
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_Nelc=Sor_N_N2+Sor_N_N+Sor_N_e;
    WAe_N_EE=sum(Sor_N_e.*E_elc_N(:,1));
end




