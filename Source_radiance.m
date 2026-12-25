function [SorRa_N2vib,SorRa_N2elc,SorRa_Nelc,SorRa_N2pelc,SorRa_Npelc,SorRa_e,radiance,QR]=...
        Source_radiance(RP,SA)

    %%%%%%%% convert to Number density %%%%%%%%%%%%%%%
    NA=6.02214076e23;
    molwSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    massSp=molwSp./NA;
    kb= 1.380649e-23; % J/K
    c=299792458; % m/s

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Bound-bound transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N2
    [Sor_N2vib_BB,Sor_N2_BB,Radi_N2_BB,QR_N2_BB] = BB_N2(RP.N2_FP_BB,RP.N2_SP_BB,RP.N2_VK_BB,RP.N2_WB_BB,RP.N2_IR_BB,RP.N2_LBH_BB, ...
                                            SA.Ttr,SA.Tv,SA.Te,SA.E_vib_N2,SA.Num_N2vib,...
                                            SA.E_elc_N2,SA.Num_N2elc,...
                                            SA.NumSp,massSp,'N2');

    %%%%%%%%%%%%%%%%%%% N
    [Sor_N_BB,Radi_N_BB,QR_N_BB]    = BB_Cal_atom(RP.N_BB,SA.Ttr,SA.Te,SA.E_elc_N,SA.Num_Nelc,SA.NumSp,massSp,'N');

    %%%%%%%%%%%%%%%%%%% N2p
    [~,Sor_N2p_BB,Radi_N2p_BB,QR_N2p_BB] = BB_N2p(RP.N2p_FN_BB,RP.N2p_SN_BB,RP.N2p_Me_BB, ...
                                            SA.Ttr,SA.Tv,SA.Te, SA.E_elc_N2p,SA.Num_N2pelc,...
                                            SA.NumSp,massSp,'N2p');

    %%%%%%%%%%%%%%%%%%% Np
    [Sor_Np_BB,Radi_Np_BB,QR_Np_BB] = BB_Cal_atom(RP.Np_BB,SA.Ttr,SA.Te,SA.E_elc_Np,SA.Num_Npelc,SA.NumSp,massSp,'Np');

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Free-bound transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N2
%     [~,Sor_N2_FB,Radi_N2_FB] = FB_N2(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
%         SA.Ttr,SA.Tv,SA.Tee, elc_lad_N2p,Num_N2pelc,massSp(3));  
      
    %%%%%%%%%%%%%%%%%% Np-N
%     [~,Sor_N_FB,Radi_N_FB] = FB_N(SA.Ttr,SA.Tv,SA.Te, ...
%                                     E_elc_N,Num_Nelc, ...
%                                     E_elc_Np,Num_Npelc,...
%                                     NumSp,massSp);

%     %%%%%%%%%%%%%%%%%%% N2p
%     [~,Sor_N2p_FB,Radi_N2p_FB] = FB_N2p(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
%         SA.Ttr,SA.Tv,SA.Te, E_elc_N2p,Num_N2pelc,massSp(3));
% 
%     %%%%%%%%%%%%%%%%%%% Np
%     [~,Sor_Np_FB,Radi_Np_FB] = FB_Np(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
%         SA.Ttr,SA.Tv,SA.Te, E_elc_N2p,Num_N2pelc,massSp(3));

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Free-Free transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N



    %%%%%%%%%%%%%%%%%%% Np





    SorRa_N2vib = Sor_N2vib_BB;
    SorRa_N2elc = Sor_N2_BB;
    SorRa_Nelc  = Sor_N_BB;
    SorRa_N2pelc= Sor_N2p_BB;
    SorRa_Npelc = Sor_Np_BB;
    SorRa_e     = 0;

    radiance    = 0;% [Radi_N2_BB'; Radi_N_BB'; Radi_N2p_BB'; Radi_Np_BB';];
    
    QR          = QR_N2_BB + QR_N_BB + QR_N2p_BB + QR_Np_BB;
end




