function [Sor_Npelc,WAe_Np_EE]=EE_Np(Ttr,Tv,Te, ...
        E_elc_Np,num_Npelc,numSp,massSp,h0, ...
        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp)

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% Np + N2 → N2 + Np %%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Np_N2=[0 0 0 0 0 0 ];
            % 2008 Park (Arrhenius K=A*(T/6000)^n*exp(-B/T)) cm3/s


    [Sor_Np_N2, ~]=Source_exc(Np_N2,Ttr,Te,Ttr, ...
                         E_elc_Np,par_elc_Np,num_Npelc,'Np',h0,... % properties for (de)excitation species
                         0,0,0,...% properties for N2 VPR
                         numSp(1),'N2'); % properties for the collisional species

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% Np + N → N + Np %%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_Np_N=0; %not considered in Annaloro's thesis
%     Np_N=[
%            0 0 0 0 0 0  ];
% 
%     [Sor_Np_N, ~]=Source_exc(Np_N,Ttr,Te,Ttr, ...
%                          E_elc_Np,par_elc_Np,num_Npelc,'Np',h0,... % properties for (de)excitation species
%                          0,0,0,...% properties for N2 VPR
%                          numSp(2),'N'); % properties for the collisional species

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%% Np + e → e + Np %%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_Np_e=0;
    Np_e=[
          0 0 0 0 0 0   ];

    [Sor_Np_e, ~]=Source_exc(Np_e,Ttr,Te,Te, ...
                         E_elc_Np,par_elc_Np,num_Npelc,'Np',h0,... % properties for (de)excitation species
                         0,0,0,...% properties for N2 VPR
                         numSp(5),'e'); % properties for the collisional species

   Sor_Npelc=Sor_Np_N2+Sor_Np_N+Sor_Np_e;
   WAe_Np_EE=sum(Sor_Np_e.*E_elc_Np(:,1));
end




