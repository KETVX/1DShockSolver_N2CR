function [Source]=Source_term_1DSource(SpecData,CP,RP,y,i,Ttr,Tv,Te,U,Moms)

    NA=6.02214076e23;
    if y(length(y)-2)~=0
        a=11;
    end
    
    if i>1
        [Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,Mol_e,Ttr,Tv,Te,~,~]=...
                get_gas(y,U,Ttr,Tv,Te,SpecData,Moms);
        
        MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc); sum(Mol_e)];
    else

        y=y./U;
        Mol_N2vib = y(1:SpecData.list(1));
        Mol_N2elc = y(SpecData.list(1)+1:SpecData.list(2));
        Mol_Nelc  = y(SpecData.list(2)+1:SpecData.list(3));
        Mol_N2pelc= y(SpecData.list(3)+1:SpecData.list(4));
        Mol_Npelc = y(SpecData.list(4)+1:SpecData.list(5));
        Mol_e     = y(length(y)-2);
        MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc);sum(Mol_e)];
    end
    
    vib_lad_N2      =SpecData.vib_lad_N2;
    vib_lad_N2(:,1) =vib_lad_N2(:,1)./NA; % convert J/mol to J/particle

    elc_lad_N2=SpecData.elc_lad_N2;
    elc_lad_N2(:,1) =elc_lad_N2(:,1)./NA; 
    elc_lad_N2(:,5) =elc_lad_N2(:,5)./NA; 
    elc_lad_N       =SpecData.elc_lad_N;
    elc_lad_N(:,1)  =elc_lad_N(:,1)./NA; 
    elc_lad_N2p       =SpecData.elc_lad_N2p;
    elc_lad_N2p(:,1)=elc_lad_N2p(:,1)./NA; 
    elc_lad_N2p(:,5)=elc_lad_N2p(:,5)./NA; 
    elc_lad_Np      =SpecData.elc_lad_Np;
    elc_lad_Np(:,1) =elc_lad_Np(:,1)./NA; 

    Status=partition(Ttr,Tv,Te,SpecData,vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);

    Status.NumSp     =MolSp.*NA;
    Status.Num_N2vib =Mol_N2vib.*NA;
    Status.Num_N2elc =Mol_N2elc.*NA;
    Status.Num_Nelc  =Mol_Nelc.*NA;
    Status.Num_N2pelc=Mol_N2pelc.*NA;
    Status.Num_Npelc =Mol_Npelc.*NA;
    Status.Num_e     =Mol_e.*NA;    %%

    Status.Ttr=Ttr; 
    Status.Tv=Tv;
    Status.Te=Te;
    Status.U=U;

    NA=6.02214076e23;
    h0Sp=[0; 472680; 1509508; 1882128;  0]./NA; % T=298K, P=1atm, convert J/mol to J/particle ,
    molwSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    massSp=molwSp./NA;

%     spmd (3)
%     if labindex==1
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%% Vibrational excitation process %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%% Molecule N2 
    [Source.Sor_N2vib_VTVe,Source.WAe_N2_Ve] = VTVVVe_N2(Ttr,Tv,Te, ...
        CP.N2_N2_VT_DR,CP.N2_N_VT_DR,CP.N2_e_Ve_DVe, ...
        Status.E_vib_N2,Status.par_vib_N2,Status.Num_N2vib,Status.NumSp);

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%% Electronic excitation process  %%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%% Molecule N2  
    Sor_N2vib_EE=0; Sor_N2_EE=zeros(size(Status.E_elc_N2,1),1); WAe_N2_EE=0;
    [Source.Sor_N2vib_EE,Source.Sor_N2_EE,Source.WAe_N2_EE] = EE_N2(Ttr,Tv,Te, ...
    Status.E_vib_N2,Status.E_elc_N2,Status.Num_N2elc,Status.Num_N2vib,Status.NumSp,massSp,h0Sp(1),...
    Status.par_vib_N2,Status.par_elc_N2,Status.par_elc_N,Status.par_elc_N2p,Status.par_elc_Np,Status.par_e,Status.par_Sp);

    [~,Source.Sor_N2_EE_source,~] = EE_N2_source(Ttr,Tv,Te, ...
        Status.E_vib_N2,Status.E_elc_N2,Status.Num_N2elc,Status.Num_N2vib,Status.NumSp,massSp,h0Sp(1),...
        Status.par_vib_N2,Status.par_elc_N2,Status.par_elc_N,Status.par_elc_N2p,Status.par_elc_Np,Status.par_e,Status.par_Sp);
    
    %%%%%%%%%%%%%%% Atom N
    Sor_N_EE=0; WAe_N_EE=0;
    [Source.Sor_N_EE,Source.WAe_N_EE] = EE_N(Ttr,Tv,Te,CP.N_e_EIE, ...
        Status.E_elc_N,Status.Num_Nelc,Status.NumSp,massSp,h0Sp(2), ...
        Status.par_vib_N2,Status.par_elc_N2,Status.par_elc_N,Status.par_elc_N2p,Status.par_elc_Np,Status.par_e,Status.par_Sp);

    Sor_N2p_EE=zeros(size(Status.E_elc_N2p,1),1); WAe_N2p_EE=0;
    Sor_Np_EE=zeros(size(Status.E_elc_Np,1),1); WAe_Np_EE=0;
    %%%%%%%%%%%%%% Molecular ion N2p
    Sor_N2p_EE=zeros(size(Status.E_elc_N2p,1),1); WAe_N2p_EE=0;
    [Source.Sor_N2p_EE,Source.WAe_N2p_EE] = EE_N2p(Ttr,Tv,Te, ...
        Status.E_elc_N2p,Status.Num_N2pelc,Status.NumSp,massSp,h0Sp(3), ...
        Status.par_vib_N2,Status.par_elc_N2,Status.par_elc_N,Status.par_elc_N2p,Status.par_elc_Np,Status.par_e,Status.par_Sp);
    
    %%%%%%%%%%%%%% Atomic ion Np
    Sor_Np_EE=zeros(size(Status.E_elc_Np,1),1); WAe_Np_EE=0;
    [Source.Sor_Np_EE,Source.WAe_Np_EE] = EE_Np(Ttr,Tv,Te, ...
        Status.E_elc_Np,Status.Num_Npelc,Status.NumSp,massSp,h0Sp(4), ...
        Status.par_vib_N2,Status.par_elc_N2,Status.par_elc_N,Status.par_elc_N2p,Status.par_elc_Np,Status.par_e,Status.par_Sp);

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%% Dissociation process %%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % N2 dissociation (ground state)
    [Source.Sor_N2vib_DVTVe, Source.Sor_N_DVTVe, Source.WAe_N2_DVe] = DVTVVVe_N2(Ttr,Tv,Te, ...
                            CP.N2_N2_VT_DR,CP.N2_N_VT_DR,CP.N2_e_Ve_DVe, ... % database
                            Status.E_vib_N2,Status.par_vib_N2,Status.Num_N2vib,h0Sp, ...% reactants
                            Status.E_elc_N, Status.par_elc_N, Status.Num_Nelc, Status.NumSp);         % products

    % N2 dissociation (excited states) 
    Sor_N2_Di=0; Sor_N_Di1=0; WAe_N2_Di=0;
    [Source.Sor_N2_Di, Source.Sor_N_Di1, Source.WAe_N2_Di,Source.Sor_N2_Di_source] = Di_N2_source(Ttr,Tv,Te, ...
                            Status.E_elc_N2,Status.par_elc_N2,Status.Num_N2elc, ... % reactants
                            Status.E_elc_N, Status.par_elc_N, Status.Num_Nelc, ...% products
                            Status.NumSp,h0Sp,i);

    Sor_N2p_Di=0; Sor_N_Di2=0; Sor_Np_Di=0; WAe_N2p_Di=0;
    % N2p dissociation 
    [Source.Sor_N2p_Di, Source.Sor_N_Di2, Source.Sor_Np_Di, Source.WAe_N2p_Di] = Di_N2p(Ttr,Tv,Te, ...
                            Status.E_elc_N2p,Status.par_elc_N2p,Status.Num_N2pelc, ...% reactants
                            Status.E_elc_N,  Status.par_elc_N,  Status.Num_Nelc,...     % products
                            Status.E_elc_Np, Status.par_elc_Np, Status.Num_Npelc,...  % products
                            Status.NumSp,h0Sp);      
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%% Ionization process %%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib_Ion=0; Sor_N2_Ion=0; Sor_N2p_Ion=0; Sor_e_N2Ion=0; WAe_N2_Ion=0;
    Sor_N_Ion=0; Sor_Np_Ion=0; Sor_e_NIon=0; WAe_N_Ion=0;

    % N2
    [Source.Sor_N2vib_Ion, Source.Sor_N2_Ion, Source.Sor_N2p_Ion, Source.Sor_e_N2Ion, Source.WAe_N2_Ion] = Ion_N2(Ttr,Tv,Te, ...
                                           Status.E_vib_N2, Status.par_vib_N2, Status.Num_N2vib, ...% reactants
                                           Status.E_elc_N2, Status.par_elc_N2, Status.Num_N2elc,...
                                           Status.E_elc_N2p,Status.par_elc_N2p,Status.Num_N2pelc, ...% products
                                           Status.par_e,    Status.NumSp,h0Sp,massSp,U);  

%     % N xxx
    [Source.Sor_N_Ion, Source.Sor_Np_Ion, Source.Sor_e_NIon, Source.WAe_N_Ion] = Ion_N(Ttr,Tv,Te, ... 
                                       Status.E_elc_N,Status.par_elc_N,Status.Num_Nelc,...% reactants
                                       Status.E_elc_Np,Status.par_elc_Np,Status.Num_Npelc, ...% products
                                       Status.par_e,Status.NumSp,h0Sp,massSp,U);
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%% Excitation transfer %%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib_ET=0; Sor_N2_ET=0; Sor_N_ET=0; Sor_N2p_ET=0; Sor_Np_ET=0; Sor_e_ET=0;
    [Source.Sor_N2vib_ET, Source.Sor_N2_ET, Source.Sor_N_ET, Source.Sor_N2p_ET, Source.Sor_Np_ET, Source.Sor_e_ET, Source.Source_ET] = ET_Sp_source( ...
                                   Ttr,Tv,Te, ... 
                                   Status.E_vib_N2, Status.par_vib_N2, Status.Num_N2vib, ...% reactants
                                   Status.E_elc_N2, Status.par_elc_N2, Status.Num_N2elc,...
                                   Status.E_elc_N,  Status.par_elc_N,  Status.Num_Nelc,...% reactants
                                   Status.E_elc_N2p,Status.par_elc_N2p,Status.Num_N2pelc, ...% products
                                   Status.E_elc_Np, Status.par_elc_Np, Status.Num_Npelc, ...% products
                                   Status.par_e,    Status.NumSp); 
    
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%% Dissociative recombination %%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %xxx
    Sor_N2vib_DR=0; Sor_N2_DR=0; Sor_N_DR=0; Sor_N2p_DR=0; Sor_Np_DR=0; Sor_e_DR=0; WAe_DR=0;
        [Source.Sor_N2vib_DR, Source.Sor_N2_DR, Source.Sor_N_DR, Source.Sor_N2p_DR, Source.Sor_Np_DR, Source.Sor_e_DR, Source.WAe_DR] = DR_Sp( ...
                                       Ttr,Tv,Te, ... 
                                       Status.E_vib_N2,Status.par_vib_N2,Status.Num_N2vib, ...% reactants
                                       Status.E_elc_N2,Status.par_elc_N2,Status.Num_N2elc,...
                                       Status.E_elc_N,Status.par_elc_N, Status.Num_Nelc,...% reactants
                                       Status.E_elc_N2p,Status.par_elc_N2p,Status.Num_N2pelc, ...% products
                                       Status.E_elc_Np,Status.par_elc_Np,Status.Num_Npelc, ...% products
                                       Status.par_e,Status.NumSp,massSp,U); 
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%% Charge exchange %%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib_CE=0; Sor_N2_CE=0; Sor_N_CE=0; Sor_N2p_CE=0; Sor_Np_CE=0; Sor_e_CE=0;
    [Source.Sor_N2vib_CE, Source.Sor_N2_CE, Source.Sor_N_CE, Source.Sor_N2p_CE, Source.Sor_Np_CE, Source.Sor_e_CE] = CE_Sp( ...
                                   Ttr,Tv,Te, ... 
                                   Status.E_vib_N2, Status.par_vib_N2, Status.Num_N2vib, ...% reactants
                                   Status.E_elc_N2, Status.par_elc_N2, Status.Num_N2elc,...
                                   Status.E_elc_N,  Status.par_elc_N,  Status.Num_Nelc,...% reactants
                                   Status.E_elc_N2p,Status.par_elc_N2p,Status.Num_N2pelc, ...% products
                                   Status.E_elc_Np, Status.par_elc_Np, Status.Num_Npelc, ...% products
                                   Status.par_e,    Status.NumSp); 

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%% Elastic collision %%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Source.WAe_ela = Elastic_collision(Ttr,Te,massSp,Status.NumSp);

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%% Summation %%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Source.Sor_N2vib = Source.Sor_N2vib_VTVe + Source.Sor_N2vib_DVTVe + Source.Sor_N2vib_EE +...
                Source.Sor_N2vib_Ion  + Source.Sor_N2vib_ET    + Source.Sor_N2vib_DR +...
                Source.Sor_N2vib_CE;

    Source.Sor_N2elc = Source.Sor_N2_EE + Source.Sor_N2_Di + Source.Sor_N2_Ion +...
                Source.Sor_N2_ET + Source.Sor_N2_DR + Source.Sor_N2_CE;

    Source.Sor_Nelc =  Source.Sor_N_EE  + Source.Sor_N_DVTVe + Source.Sor_N_Di1 + Source.Sor_N_Di2 +...
                Source.Sor_N_Ion + Source.Sor_N_ET    + Source.Sor_N_DR  + Source.Sor_N_CE;

    Source.Sor_N2pelc= Source.Sor_N2p_EE+ Source.Sor_N2p_Di + Source.Sor_N2p_Ion + Source.Sor_N2p_ET+ Source.Sor_N2p_DR +...
                Source.Sor_N2p_CE;

    Source.Sor_Npelc = Source.Sor_Np_EE + Source.Sor_Np_Di + Source.Sor_Np_Ion + Source.Sor_Np_ET +...
                Source.Sor_Np_DR + Source.Sor_Np_CE;

    Source.Sor_e = Source.Sor_e_N2Ion + Source.Sor_e_NIon +Source.Sor_e_ET +Source.Sor_e_DR + Source.Sor_e_CE;

    Source.WAe_Inela = Source.WAe_N2_Ve  + Source.WAe_N2_EE + Source.WAe_N_EE   + Source.WAe_N2p_EE + Source.WAe_Np_EE +...
                Source.WAe_N2_DVe + Source.WAe_N2_Di + Source.WAe_N2p_Di + Source.WAe_N2_Ion + Source.WAe_N_Ion +...
                Source.WAe_DR;

    Source.WAe = Source.WAe_ela + Source.WAe_Inela;


    %%%%%%%% convert to number density %%%%%%%%%%%%%%%
    NA=6.02214076e23;
    molwSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    massSp=molwSp./NA;
    kb= 1.380649e-23; % J/K
    c=299792458; % m/s

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Bound-bound transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N2
    [Source.Sor_N2vib_BB,Source.Sor_N2_BB,Source.Radi_N2_BB,Source.QR_N2_BB] = BB_N2(RP.N2_FP_BB,RP.N2_SP_BB,RP.N2_VK_BB,RP.N2_WB_BB,RP.N2_IR_BB,RP.N2_LBH_BB, ...
                                            Ttr,Tv,Te,Status.E_vib_N2,Status.Num_N2vib,...
                                            Status.E_elc_N2,Status.Num_N2elc,...
                                            Status.NumSp,massSp,'N2');

    %%%%%%%%%%%%%%%%%%% N
    [Source.Sor_N_BB,Source.Radi_N_BB,Source.QR_N_BB]    = BB_Cal_atom(RP.N_BB,Ttr,Te,Status.E_elc_N,Status.Num_Nelc,Status.NumSp,massSp,'N');

    %%%%%%%%%%%%%%%%%%% N2p
    [~,Source.Sor_N2p_BB,Source.Radi_N2p_BB,Source.QR_N2p_BB] = BB_N2p(RP.N2p_FN_BB,RP.N2p_SN_BB,RP.N2p_Me_BB, ...
                                            Ttr,Tv,Te, Status.E_elc_N2p,Status.Num_N2pelc,...
                                            Status.NumSp,massSp,'N2p');

    %%%%%%%%%%%%%%%%%%% Np
    [Source.Sor_RP.N2p_Me_BB,Source.Radi_RP.N2p_Me_BB,Source.QR_RP.N2p_Me_BB] = BB_Cal_atom(RP.Np_BB,Ttr,Te,Status.E_elc_Np,Status.Num_Npelc,Status.NumSp,massSp,'Np');

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Free-bound transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N2
%     [~,Sor_N2_FB,Radi_N2_FB] = FB_N2(RP.N2p_FN_BB,RP.N2p_SN_BB,RP.N2p_Me_BB, ...
%         Ttr,Tv,Tee, elc_lad_N2p,num_N2pelc,massSp(3));  
      
    %%%%%%%%%%%%%%%%%% Np-N
%     [~,Sor_N_FB,Radi_N_FB] = FB_N(Ttr,Tv,Te, ...
%                                     E_elc_N,num_Nelc, ...
%                                     E_elc_Np,num_Npelc,...
%                                     numSp,massSp);

%     %%%%%%%%%%%%%%%%%%% N2p
%     [~,Sor_N2p_FB,Radi_N2p_FB] = FB_N2p(RP.N2p_FN_BB,RP.N2p_SN_BB,RP.N2p_Me_BB, ...
%         Ttr,Tv,Te, Status.E_elc_N2p,num_N2pelc,massSp(3));
% 
%     %%%%%%%%%%%%%%%%%%% Np
%     [~,Sor_Np_FB,Radi_Np_FB] = FB_Np(RP.N2p_FN_BB,RP.N2p_SN_BB,RP.N2p_Me_BB, ...
%         Ttr,Tv,Te, Status.E_elc_N2p,num_N2pelc,massSp(3));

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Free-Free transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N

    %%%%%%%%%%%%%%%%%%% Np

    Source.SorRa_N2vib = Source.Sor_N2vib_BB;
    Source.SorRa_N2elc = Source.Sor_N2_BB;
    Source.SorRa_Nelc  = Source.Sor_N_BB;
    Source.SorRa_N2pelc= Source.Sor_N2p_BB;
    Source.SorRa_Npelc = Source.Sor_RP.N2p_Me_BB;
    Source.SorRa_e     = 0;

    Source.radiance    = 0;% [Radi_N2_BB'; Radi_N_BB'; Radi_N2p_BB'; Radi_RP.N2p_Me_BB';];
    
    Source.QR          = Source.QR_N2_BB + Source.QR_N_BB + Source.QR_N2p_BB + Source.QR_RP.N2p_Me_BB;
end




