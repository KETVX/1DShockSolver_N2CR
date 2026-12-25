function Source=Source_term_HBSource( ...
                 N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe,N_e_EIE, ...% vib database 
                 N2_FP_BB,N2_SP_BB,N2_VK_BB,N2_WB_BB,N2_IR_BB,N2_LBH_BB, ...% N2 radiance
                 N_BB,Np_BB, ...% N Np radiance
                 N2p_FN_BB,N2p_SN_BB,N2p_Me_BB,...% N2p radiance
                 Ttr,Tv,Te,T_elc,...% temperatures
                 y,...% molar density
                 vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np,list,i,mode,Sp_list) % energy level

    NA=6.02214076e23; kb= 1.380649e-23; % J/K
    U=0;
%     format='Ttr=%10.4f    Te=%10.4f\n';
%     fprintf(format,Ttr,Te);

    y=y;
    Mol_N2vib = y(1:list(1));
    Mol_N2elc = y(list(1)+1:list(2));
    Mol_Nelc  = y(list(2)+1:list(3));
    Mol_N2pelc= y(list(3)+1:list(4));
    Mol_Npelc = y(list(4)+1:list(5));
    Mol_e     = y(length(y)-2);
    Hh  = y(length(y)-1);
    He  = y(length(y));
    MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc);sum(Mol_e)];
   
    NumSp=MolSp.*NA;
    Num_N2vib=Mol_N2vib.*NA;
    Num_N2elc=Mol_N2elc.*NA;
    Num_Nelc=Mol_Nelc.*NA;
    Num_N2pelc=Mol_N2pelc.*NA;
    Num_Npelc=Mol_Npelc.*NA;
    Num_e=Mol_e.*NA;

    vib_lad_N2(:,1)=vib_lad_N2(:,1)./NA; % convert J/mol to J/particle
    elc_lad_N2(:,1)=elc_lad_N2(:,1)./NA; 
    elc_lad_N2(:,5)=elc_lad_N2(:,5)./NA; 
    elc_lad_N(:,1)=elc_lad_N(:,1)./NA; 
    elc_lad_N2p(:,1)=elc_lad_N2p(:,1)./NA; 
    elc_lad_N2p(:,5)=elc_lad_N2p(:,5)./NA; 
    elc_lad_Np(:,1)=elc_lad_Np(:,1)./NA; 

    [par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp,...
        E_vib_N2,E_elc_N2,E_elc_N,E_elc_N2p,E_elc_Np,E_e]=...
        partition(Ttr,Tv,Te,vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);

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
        N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe, ...
        E_vib_N2,par_vib_N2,Num_N2vib,NumSp);

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%% Electronic excitation process  %%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%% Molecule N2  
    Sor_N2vib_EE=0; Sor_N2_EE=zeros(size(E_elc_N2,1),1); WAe_N2_EE=0;
    [Source.Sor_N2vib_EE,Source.Sor_N2_EE,Source.WAe_N2_EE] = EE_N2(Ttr,Tv,Te, ...
    E_vib_N2,E_elc_N2,Num_N2elc,Num_N2vib,NumSp,massSp,h0Sp(1),...
    par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);

    [~,Source.Sor_N2_EE_source,~] = EE_N2_source(Ttr,Tv,Te, ...
        E_vib_N2,E_elc_N2,Num_N2elc,Num_N2vib,NumSp,massSp,h0Sp(1),...
        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);
    
    %%%%%%%%%%%%%%% Atom N
    Sor_N_EE=0; WAe_N_EE=0;
    [Source.Sor_N_EE,Source.WAe_N_EE] = EE_N(Ttr,Tv,Te,N_e_EIE, ...
        E_elc_N,Num_Nelc,NumSp,massSp,h0Sp(2), ...
        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);

    Sor_N2p_EE=zeros(size(E_elc_N2p,1),1); WAe_N2p_EE=0;
    Sor_Np_EE=zeros(size(E_elc_Np,1),1); WAe_Np_EE=0;
    %%%%%%%%%%%%%% Molecular ion N2p
    Sor_N2p_EE=zeros(size(E_elc_N2p,1),1); WAe_N2p_EE=0;
    [Source.Sor_N2p_EE,Source.WAe_N2p_EE] = EE_N2p(Ttr,Tv,Te, ...
        E_elc_N2p,Num_N2pelc,NumSp,massSp,h0Sp(3), ...
        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);
    
    %%%%%%%%%%%%%% Atomic ion Np
    Sor_Np_EE=zeros(size(E_elc_Np,1),1); WAe_Np_EE=0;
    [Source.Sor_Np_EE,Source.WAe_Np_EE] = EE_Np(Ttr,Tv,Te, ...
        E_elc_Np,Num_Npelc,NumSp,massSp,h0Sp(4), ...
        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%% Dissociation process %%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % N2 dissociation (ground state)
    [Source.Sor_N2vib_DVTVe, Source.Sor_N_DVTVe, Source.WAe_N2_DVe] = DVTVVVe_N2(Ttr,Tv,Te, ...
                            N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe, ... % database
                            E_vib_N2,par_vib_N2,Num_N2vib,h0Sp, ...% reactants
                            E_elc_N, par_elc_N, Num_Nelc, NumSp);         % products

    % N2 dissociation (excited states) 
    Sor_N2_Di=0; Sor_N_Di1=0; WAe_N2_Di=0;
    [Source.Sor_N2_Di, Source.Sor_N_Di1, Source.WAe_N2_Di,Source.Sor_N2_Di_source] = Di_N2_source(Ttr,Tv,Te, ...
                            E_elc_N2,par_elc_N2,Num_N2elc, ... % reactants
                            E_elc_N, par_elc_N, Num_Nelc, ...% products
                            NumSp,h0Sp,i);

    Sor_N2p_Di=0; Sor_N_Di2=0; Sor_Np_Di=0; WAe_N2p_Di=0;
    % N2p dissociation 
    [Source.Sor_N2p_Di, Source.Sor_N_Di2, Source.Sor_Np_Di, Source.WAe_N2p_Di] = Di_N2p(Ttr,Tv,Te, ...
                            E_elc_N2p,par_elc_N2p,Num_N2pelc, ...% reactants
                            E_elc_N,  par_elc_N,  Num_Nelc,...     % products
                            E_elc_Np, par_elc_Np, Num_Npelc,...  % products
                            NumSp,h0Sp);      
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%% Ionization process %%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib_Ion=0; Sor_N2_Ion=0; Sor_N2p_Ion=0; Sor_e_N2Ion=0; WAe_N2_Ion=0;
    Sor_N_Ion=0; Sor_Np_Ion=0; Sor_e_NIon=0; WAe_N_Ion=0;

    % N2
    [Source.Sor_N2vib_Ion, Source.Sor_N2_Ion, Source.Sor_N2p_Ion, Source.Sor_e_N2Ion, Source.WAe_N2_Ion] = Ion_N2(Ttr,Tv,Te, ...
                                           E_vib_N2,par_vib_N2,Num_N2vib, ...% reactants
                                           E_elc_N2,par_elc_N2,Num_N2elc,...
                                           E_elc_N2p,par_elc_N2p,Num_N2pelc, ...% products
                                           par_e,NumSp,h0Sp,massSp,U);  

%     % N xxx
    [Source.Sor_N_Ion, Source.Sor_Np_Ion, Source.Sor_e_NIon, Source.WAe_N_Ion] = Ion_N(Ttr,Tv,Te, ... 
                                       E_elc_N,par_elc_N,Num_Nelc,...% reactants
                                       E_elc_Np,par_elc_Np,Num_Npelc, ...% products
                                       par_e,NumSp,h0Sp,massSp,U);
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%% Excitation transfer %%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib_ET=0; Sor_N2_ET=0; Sor_N_ET=0; Sor_N2p_ET=0; Sor_Np_ET=0; Sor_e_ET=0;
    [Source.Sor_N2vib_ET, Source.Sor_N2_ET, Source.Sor_N_ET, Source.Sor_N2p_ET, Source.Sor_Np_ET, Source.Sor_e_ET, Source.Source_ET] = ET_Sp_source( ...
                                   Ttr,Tv,Te, ... 
                                   E_vib_N2,par_vib_N2,Num_N2vib, ...% reactants
                                   E_elc_N2,par_elc_N2,Num_N2elc,...
                                   E_elc_N,par_elc_N,Num_Nelc,...% reactants
                                   E_elc_N2p,par_elc_N2p,Num_N2pelc, ...% products
                                   E_elc_Np,par_elc_Np,Num_Npelc, ...% products
                                   par_e,NumSp); 
    
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%% Dissociative recombination %%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %xxx
    Sor_N2vib_DR=0; Sor_N2_DR=0; Sor_N_DR=0; Sor_N2p_DR=0; Sor_Np_DR=0; Sor_e_DR=0; WAe_DR=0;
        [Source.Sor_N2vib_DR, Source.Sor_N2_DR, Source.Sor_N_DR, Source.Sor_N2p_DR, Source.Sor_Np_DR, Source.Sor_e_DR, Source.WAe_DR] = DR_Sp( ...
                                       Ttr,Tv,Te, ... 
                                       E_vib_N2,par_vib_N2,Num_N2vib, ...% reactants
                                       E_elc_N2,par_elc_N2,Num_N2elc,...
                                       E_elc_N,par_elc_N,Num_Nelc,...% reactants
                                       E_elc_N2p,par_elc_N2p,Num_N2pelc, ...% products
                                       E_elc_Np,par_elc_Np,Num_Npelc, ...% products
                                       par_e,NumSp,massSp,U); 
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%% Charge exchange %%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib_CE=0; Sor_N2_CE=0; Sor_N_CE=0; Sor_N2p_CE=0; Sor_Np_CE=0; Sor_e_CE=0;
    [Source.Sor_N2vib_CE, Source.Sor_N2_CE, Source.Sor_N_CE, Source.Sor_N2p_CE, Source.Sor_Np_CE, Source.Sor_e_CE] = CE_Sp( ...
                                   Ttr,Tv,Te, ... 
                                   E_vib_N2,par_vib_N2,Num_N2vib, ...% reactants
                                   E_elc_N2,par_elc_N2,Num_N2elc,...
                                   E_elc_N,par_elc_N,Num_Nelc,...% reactants
                                   E_elc_N2p,par_elc_N2p,Num_N2pelc, ...% products
                                   E_elc_Np,par_elc_Np,Num_Npelc, ...% products
                                   par_e,NumSp); 

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%% Elastic collision %%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Source.WAe_ela = Elastic_collision(Ttr,Te,massSp,NumSp);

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
    [Source.Sor_N2vib_BB,Source.Sor_N2_BB,Source.Radi_N2_BB,Source.QR_N2_BB] = BB_N2(N2_FP_BB,N2_SP_BB,N2_VK_BB,N2_WB_BB,N2_IR_BB,N2_LBH_BB, ...
                                            Ttr,Tv,Te,E_vib_N2,Num_N2vib,...
                                            E_elc_N2,Num_N2elc,...
                                            NumSp,massSp,'N2');

    %%%%%%%%%%%%%%%%%%% N
    [Source.Sor_N_BB,Source.Radi_N_BB,Source.QR_N_BB]    = BB_Cal_atom(N_BB,Ttr,Te,E_elc_N,Num_Nelc,NumSp,massSp,'N');

    %%%%%%%%%%%%%%%%%%% N2p
    [~,Source.Sor_N2p_BB,Source.Radi_N2p_BB,Source.QR_N2p_BB] = BB_N2p(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
                                            Ttr,Tv,Te, E_elc_N2p,Num_N2pelc,...
                                            NumSp,massSp,'N2p');

    %%%%%%%%%%%%%%%%%%% Np
    [Source.Sor_Np_BB,Source.Radi_Np_BB,Source.QR_Np_BB] = BB_Cal_atom(Np_BB,Ttr,Te,E_elc_Np,Num_Npelc,NumSp,massSp,'Np');

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Free-bound transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N2
%     [~,Sor_N2_FB,Radi_N2_FB] = FB_N2(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
%         Ttr,Tv,Tee, elc_lad_N2p,num_N2pelc,massSp(3));  
      
    %%%%%%%%%%%%%%%%%% Np-N
%     [~,Sor_N_FB,Radi_N_FB] = FB_N(Ttr,Tv,Te, ...
%                                     E_elc_N,num_Nelc, ...
%                                     E_elc_Np,num_Npelc,...
%                                     numSp,massSp);

%     %%%%%%%%%%%%%%%%%%% N2p
%     [~,Sor_N2p_FB,Radi_N2p_FB] = FB_N2p(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
%         Ttr,Tv,Te, E_elc_N2p,num_N2pelc,massSp(3));
% 
%     %%%%%%%%%%%%%%%%%%% Np
%     [~,Sor_Np_FB,Radi_Np_FB] = FB_Np(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
%         Ttr,Tv,Te, E_elc_N2p,num_N2pelc,massSp(3));

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Free-Free transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N

    %%%%%%%%%%%%%%%%%%% Np

    Source.SorRa_N2vib = Source.Sor_N2vib_BB;
    Source.SorRa_N2elc = Source.Sor_N2_BB;
    Source.SorRa_Nelc  = Source.Sor_N_BB;
    Source.SorRa_N2pelc= Source.Sor_N2p_BB;
    Source.SorRa_Npelc = Source.Sor_Np_BB;
    Source.SorRa_e     = 0;

    Source.radiance    = 0;% [Radi_N2_BB'; Radi_N_BB'; Radi_N2p_BB'; Radi_Np_BB';];
    
    Source.QR          = Source.QR_N2_BB + Source.QR_N_BB + Source.QR_N2p_BB + Source.QR_Np_BB;
end
