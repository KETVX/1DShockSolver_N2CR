function [Source]=Source_term(SpecData,CollPro,RadiPro,y,i,...
                              Ttr,Tv,Te,U,Moms)

    NA=6.02214076e23;
    if y(length(y)-2)~=0
        a=11;
    end
    
    if i>1
        [Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,Mol_e,Ttr,Tv,Te,~,~]=...
                get_gas(y,U,Ttr,Tv,Te,SpecData,Moms,1e-10,80);
        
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

    Status=partition(Ttr,Tv,Tv,Te,SpecData,vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);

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

    %%%%%%%%%%%%%%%%%%%%%% Collisional processes %%%%%%%%%%%%%%%%%%%%%%
    [SorCo_N2vib,SorCo_N2elc,SorCo_Nelc,SorCo_N2pelc,SorCo_Npelc,SorCo_e,WAe]=...
        Source_collision(CollPro,Status,i);

    %%
    %%%%%%%%%%%%%%%%%%%%%% Radiative processes %%%%%%%%%%%%%%%%%%%%%%
    SorRa_N2vib=0; SorRa_N2elc=0; SorRa_Nelc=0; SorRa_N2pelc=0; SorRa_Npelc=0; SorRa_e=0; QR=0;
    [SorRa_N2vib,SorRa_N2elc,SorRa_Nelc,SorRa_N2pelc,SorRa_Npelc,SorRa_e,radiance,QR]=...
        Source_radiance(RadiPro,Status);

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%% Summation %%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib  = (SorCo_N2vib  + SorRa_N2vib)/NA;
    Sor_N2elc  = (SorCo_N2elc  + SorRa_N2elc)/NA;
    Sor_Nelc   = (SorCo_Nelc   + SorRa_Nelc)/NA;
    Sor_N2pelc = (SorCo_N2pelc + SorRa_N2pelc)/NA;
    Sor_Npelc  = (SorCo_Npelc  + SorRa_Npelc)/NA;
    Sor_e      = (SorCo_e      + SorRa_e)/NA;
    
    source_hEc =  WAe - QR;
    source_eEc = -WAe;

    if Sor_e ~=0
        a=11;
    end

    Source=[Sor_N2vib; Sor_N2elc; Sor_Nelc; Sor_N2pelc; Sor_Npelc; Sor_e; source_hEc; source_eEc;];
end



