function [Sor_N2vib_BB,Sor_N2_BB,Radi_N2_BB,QR_N2BB] = BB_N2(N2_FP_BB,N2_SP_BB,N2_VK_BB,N2_WB_BB,N2_IR_BB,N2_LBH_BB, ...
        Ttr,Tv,Te,vib_lad_N2,num_N2vib,...
        elc_lad_N2,num_N2elc,...
        numSp,massSp,species)


%%%%%%%%%%%%%%%%%%%%%%%%%%%% First-positive B→A %%%%%%%%%%%%%%%%%%%%%%%%
    elc_upper=3; vib_max_upper=elc_lad_N2(elc_upper,7);
    elc_lower=2; vib_max_lower=elc_lad_N2(elc_lower,7);
    Y_FPu=[elc_lad_N2(elc_upper,9:12)];
    Y_FPl=[elc_lad_N2(elc_lower,9:12)];

    [~,Sor_N2_FP,Radi_N2_FP, QR_FP]=BB_Cal_molecule(N2_FP_BB, Ttr, Tv, Te, ...
        Y_FPu,Y_FPl,vib_max_upper,vib_max_lower,elc_upper,elc_lower,... 
        vib_lad_N2,num_N2vib, ...
        elc_lad_N2,num_N2elc,...
        numSp,massSp,species);

%%%%%%%%%%%%%%%%%%%%%%%%%%%% Second-positive C→B %%%%%%%%%%%%%%%%%%%%%%%%
    elc_upper=10; vib_max_upper=elc_lad_N2(elc_upper,7);
    elc_lower=3; vib_max_lower=elc_lad_N2(elc_lower,7);
    Y_SPu=[elc_lad_N2(10,9:12)];
    Y_SPl=[elc_lad_N2(3,9:12)];

    [~,Sor_N2_SP,Radi_N2_SP, QR_SP]=BB_Cal_molecule(N2_SP_BB, Ttr, Tv, Te, ...
        Y_SPu,Y_SPl,vib_max_upper,vib_max_lower,elc_upper,elc_lower,... %upper/lower state max vib levels,  upper/lower electronic state
        vib_lad_N2,num_N2vib, ...
        elc_lad_N2,num_N2elc,...
        numSp,massSp,species);

%%%%%%%%%%%%%%%%%%%%%%%%%%%% Vegard-Kaplan A→X %%%%%%%%%%%%%%%%%%%%%%%%
    elc_upper=2; vib_max_upper=elc_lad_N2(elc_upper,7);
    elc_lower=1; vib_max_lower=elc_lad_N2(elc_lower,7);
    Y_VKu=[elc_lad_N2(2,9:12)];
    Y_VKl=[elc_lad_N2(1,9:12)];

    [Sor_N2vib_VK,Sor_N2_VK,Radi_N2_VK, QR_VK]=BB_Cal_molecule(N2_VK_BB, Ttr, Tv, Te, ...
        Y_VKu,Y_VKl,vib_max_upper,vib_max_lower,elc_upper,elc_lower,... %upper/lower state max vib levels,  upper/lower electronic state
        vib_lad_N2,num_N2vib, ...
        elc_lad_N2,num_N2elc,...
        numSp,massSp,species);

%%%%%%%%%%%%%%%%%%%%%%%%%%%% Wu-Benesch W→B %%%%%%%%%%%%%%%%%%%%%%%%%%%%
    elc_upper=4; vib_max_upper=elc_lad_N2(elc_upper,7);
    elc_lower=3; vib_max_lower=elc_lad_N2(elc_lower,7);
    Y_WBu=[elc_lad_N2(4,9:12)];
    Y_WBl=[elc_lad_N2(3,9:12)];

    [~,Sor_N2_WB,Radi_N2_WB, QR_WB]=BB_Cal_molecule(N2_WB_BB, Ttr, Tv, Te, ...
        Y_WBu,Y_WBl,vib_max_upper,vib_max_lower,elc_upper,elc_lower,... %upper/lower state max vib levels,  upper/lower electronic state
        vib_lad_N2,num_N2vib, ...
        elc_lad_N2,num_N2elc,...
        numSp,massSp,species);

%%%%%%%%%%%%%%%%%%%%%%%%%%%% IR afterglow B'→B %%%%%%%%%%%%%%%%%%%%%%%%%%%%
    elc_upper=5; vib_max_upper=elc_lad_N2(elc_upper,7);
    elc_lower=3; vib_max_lower=elc_lad_N2(elc_lower,7);
    Y_IRu=[elc_lad_N2(5,9:12)];
    Y_IRl=[elc_lad_N2(3,9:12)];

    [~,Sor_N2_IR,Radi_N2_IR, QR_IR]=BB_Cal_molecule(N2_IR_BB, Ttr, Tv, Te, ...
        Y_IRu,Y_IRl,vib_max_upper,vib_max_lower,elc_upper,elc_lower,... %upper/lower state max vib levels,  upper/lower electronic state
        vib_lad_N2,num_N2vib, ...
        elc_lad_N2,num_N2elc,...
        numSp,massSp,species);

%%%%%%%%%%%%%%%%%%%%%%%%%%%% Lyman-Birge-Hopfield a1→X %%%%%%%%%%%%%%%%%%%%%%%%%%%%
    elc_upper=7; vib_max_upper=elc_lad_N2(elc_upper,7);
    elc_lower=1; vib_max_lower=elc_lad_N2(elc_lower,7);
    Y_LBHu=[elc_lad_N2(7,9:12)];
    Y_LBHl=[elc_lad_N2(1,9:12)];

    [Sor_N2vib_LBH,Sor_N2_LBH,Radi_N2_LBH, QR_LBH]=BB_Cal_molecule(N2_LBH_BB, Ttr, Tv, Te, ...
        Y_LBHu,Y_LBHl,vib_max_upper,vib_max_lower,elc_upper,elc_lower,... %upper/lower state max vib levels,  upper/lower electronic state
        vib_lad_N2,num_N2vib, ...
        elc_lad_N2,num_N2elc,...
        numSp,massSp,species);

    Sor_N2vib_BB= Sor_N2vib_VK + Sor_N2vib_LBH;
    Sor_N2_BB   = Sor_N2_FP + Sor_N2_SP + Sor_N2_VK + ...
                  Sor_N2_WB + Sor_N2_IR + Sor_N2_LBH;
    Radi_N2_BB  = 0; %cat(3, Radi_N2_FP, Radi_N2_SP, Radi_N2_VK, Radi_N2_WB, Radi_N2_IR, Radi_N2_LBH);
    QR_N2BB     = QR_FP + QR_SP + QR_VK + QR_WB + QR_IR + QR_LBH;
end






