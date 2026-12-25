function [Ttr,Tv_N2X,Te,Hh,He,k]=get_gas_AdiRet(y,Ttr,Tv,Te,...
                    vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np,...
                    list)
    kb= 1.380649e-23;
    Ttrold=Ttr;Teold=Te;

    NA=6.02214076e23;
    molwSp=[0.0280134; 0.0140067;  0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    Mol_N2vib = y(1:list(1));
    Mol_N2elc = y(list(1)+1:list(2));
    Mol_Nelc  = y(list(2)+1:list(3));
    Mol_N2pelc= y(list(3)+1:list(4));
    Mol_Npelc = y(list(4)+1:list(5));
    Mol_e     = y(length(y)-2);
    Hh=y(length(y)-1);
    He=y(length(y));
    MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc);sum(Mol_e);];
    DenSp=MolSp.*molwSp;
    Tv_N2X= get_Tvib(Mol_N2vib,vib_lad_N2(:,1),Tv(1));

    Ttrold=Ttr;Teold=Te;
    if He==0 ||  Mol_e==0 
        Te=Tv_N2X;
    else 
        Te=He/(3/2*Mol_e*NA*kb + Mol_e*NA*kb);
    end

    % calculation errors at present
    error_Ehc = (Hh - calc_Hh0(DenSp,Ttr,Te,0,...
                                    Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,...
                                    vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np));
    errortotal=abs(error_Ehc/Hh);
    k=0;

    % Newton interation for gas properties
    while errortotal>1e-10
        k=k+1;

        % Small variation in Ttr
        Tchange=1;
        Ttrp=Ttr+Tchange;
        EhC_errorT = Hh - calc_Hh0(DenSp,Ttrp,Te,0,...
                                        Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,...
                                        vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);
        dEhCdT=(EhC_errorT-error_Ehc)/Tchange;

        A=dEhCdT;
        b=-error_Ehc;
        x=A\b;

        % Make the change
        MaxChange=0.2;
        if abs(x/Ttr)>MaxChange
            x=MaxChange*Ttr*x/abs(x);
        end       

        Ttr=Ttr+ x;  

        %%%%%%%%%%%%%%%%%% calculate errors at present %%%%%%%%%%%%%%%%%%
        error_Ehc = Hh - calc_Hh0(DenSp,Ttr,Te,0,...
                                        Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,...
                                        vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);

        errortotal=abs(error_Ehc/Hh);
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        if (k>500)
            
            format='Interation too slow in get_gas, k= %d, errortotal=%6.4e \n';
            fprintf(format,k,errortotal);

            if errortotal>1e-5
                Te=He/(3/2*Mol_e*NA*kb + Mol_e*NA*kb);
                Ttr=Ttrold;
%                 Mol_N2vib=Mol_N2vibold;   Mol_N2elc=Mol_N2elcold; Mol_Nelc=Mol_Nelcold; 
%                 Mol_N2pelc=Mol_N2pelcold; Mol_Npelc=Mol_Npelcold; Mol_e=Mol_eold;
            else
                
            end
            break;
        end

    end

    if abs(imag(Ttr))>0
        Ttr=Ttrold; Te=Teold;
    end

    if isnan(Ttr)==1
        b=1;
    end

    if Mol_e~=0
        a=11;
    end
    if Mol_e==0
        Te=Teold;
    end
end
    
function He0=calc_He0(DenSp,Mol_e,U,Te) % J/m3
    kb= 1.380649e-23;  NA=6.02214076e23;
    num_e=Mol_e*NA;    nSp=5;
    He0  = 3/2*num_e*kb*Te + num_e*kb*Te + DenSp(nSp)*U*U/2;
end



