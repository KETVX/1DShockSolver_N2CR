function [Sor_N2vib_BB,Sor_N2p_BB,Radi_N2p_BB,QR_N2p_BB] = BB_N2p(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
                                    Ttr,Tv,Te,elc_lad_N2p,num_N2pelc,...
                                    numSp,massSp,species)

%%%%%%%%%%%%%%%%%%%%%%%%%%%% First-negative %%%%%%%%%%%%%%%%%%%%%%%%
    elc_upper=3; vib_max_upper=elc_lad_N2p(elc_upper,7);
    elc_lower=1; vib_max_lower=elc_lad_N2p(elc_lower,7);
    Y_FNu=[elc_lad_N2p(elc_upper,9:12)];
    Y_FNl=[elc_lad_N2p(elc_lower,9:12)];

    [~,Sor_N2p_FN,Radi_N2p_FN, QR_FN]=BB_Cal_molecule(N2p_FN_BB, Ttr, Tv, Te, ...
        Y_FNu,Y_FNl,vib_max_upper,vib_max_lower,elc_upper,elc_lower,... %upper/lower state max vib levels,  upper/lower electronic state
        0,0, ...
        elc_lad_N2p,num_N2pelc,...
        numSp,massSp,species);

%%%%%%%%%%%%%%%%%%%%%%%%%%%% Second-negative %%%%%%%%%%%%%%%%%%%%%%%%
    elc_upper=5; vib_max_upper=elc_lad_N2p(elc_upper,7);
    elc_lower=1; vib_max_lower=elc_lad_N2p(elc_lower,7);
    Y_SNu=[elc_lad_N2p(elc_upper,9:12)];
    Y_SNl=[elc_lad_N2p(elc_lower,9:12)];
    
    [~,Sor_N2p_SP,Radi_N2p_SP, QR_SN]=BB_Cal_molecule(N2p_SN_BB, Ttr, Tv, Te, ...
        Y_SNu,Y_SNl,vib_max_upper,vib_max_lower,elc_upper,elc_lower,... %upper/lower state max vib levels,  upper/lower electronic state
        0,0, ...
        elc_lad_N2p,num_N2pelc,...
        numSp,massSp,species);

%%%%%%%%%%%%%%%%%%%%%%%%%%%% Meinel %%%%%%%%%%%%%%%%%%%%%%%%
    elc_upper=2; vib_max_upper=elc_lad_N2p(elc_upper,7);
    elc_lower=1; vib_max_lower=elc_lad_N2p(elc_lower,7);
    Y_Meu=[elc_lad_N2p(elc_upper,9:12)];
    Y_Mel=[elc_lad_N2p(elc_lower,9:12)];

    [~,Sor_N2p_Me,Radi_N2p_Me, QR_Me]=BB_Cal_molecule(N2p_Me_BB, Ttr, Tv, Te, ...
        Y_Meu,Y_Mel,vib_max_upper,vib_max_lower,elc_upper,elc_lower,... %upper/lower state max vib levels,  upper/lower electronic state
        0,0, ...
        elc_lad_N2p,num_N2pelc,...
        numSp,massSp,species);

    Sor_N2vib_BB= 0;
    Sor_N2p_BB  = Sor_N2p_FN + Sor_N2p_SP + Sor_N2p_Me;
    Radi_N2p_BB = 0; %cat(3, Radi_N2p_FN, Radi_N2p_SP, Radi_N2p_Me);
    QR_N2p_BB   = QR_FN + QR_SN + QR_Me;

end






