function [Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,Mol_e,Ttr,Tv_N2X,Te,Hh0,He0,U,k]=...
            get_gas(y,U,Ttr,Tv,Te,...
                    vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np,...
                    list,Moms)

    Ttrold=Ttr;Teold=Te;

    NA=6.02214076e23;
    molwSp=[0.0280134; 0.0140067;  0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    Mol_N2vib = y(1:list(1))./U;
    Mol_N2elc = y(list(1)+1:list(2))./U;
    Mol_Nelc  = y(list(2)+1:list(3))./U;
    Mol_N2pelc= y(list(3)+1:list(4))./U;
    Mol_Npelc = y(list(4)+1:list(5))./U;
    Mol_e     = y(length(y)-2)./U;
    UHh0=y(length(y)-1);
    UHe0=y(length(y));
    MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc);sum(Mol_e);];
    DenSp=MolSp.*molwSp;
    Tv_N2X= get_Tvib(Mol_N2vib,vib_lad_N2(:,1),Tv);



%     eq1 = Moms - calc_Moms(y,x(1),x(2),x(3));
%     fun = @(x)[eq1; eq2; eq3];
    
    function F = root3d(x,y,list,Tv_N2X,Moms,vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np)
        F(1) = Moms - calc_Moms(y,list,x(1),x(2),x(3));
        F(2) = error_Hh0(y,list,x(1),x(2),x(3),Tv_N2X,vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);
        F(3) = error_He0(y,list,x(1),x(3));
    end

    x0=[U, Ttr, Te];
    opts = optimoptions('fsolve','Display','iter','Algorithm','levenberg-marquardt');
    xnew= fsolve(@(x) root3d(x,y,list,Tv_N2X,Moms,vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np), ...
        x0,opts);

    Mol_N2vib = y(1:list(1))./U;
    Mol_N2elc = y(list(1)+1:list(2))./U;
    Mol_Nelc  = y(list(2)+1:list(3))./U;
    Mol_N2pelc= y(list(3)+1:list(4))./U;
    Mol_Npelc = y(list(4)+1:list(5))./U;
    Mol_e     = y(length(y)-2)./U;
    Hh0=y(length(y)-1)/U;
    He0=y(length(y))/U;
    Tv_N2X= get_Tvib(Mol_N2vib,vib_lad_N2(:,1),Tv);
    U=xnew(1); Ttr=xnew(2); Te=xnew(3); k=1;

end

function Moms=calc_Moms(y,list,U,Ttr,Te) % J/m3
    NA=6.02214076e23; kb= 1.380649e-23; Runi=NA*kb; nSp=5;
    molwSp=[0.0280134; 0.0140067;  0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    RSp=Runi./molwSp; %J/(K*kg) 
    Mol_N2vib = y(1:list(1))./U;
    Mol_N2elc = y(list(1)+1:list(2))./U;
    Mol_Nelc  = y(list(2)+1:list(3))./U;
    Mol_N2pelc= y(list(3)+1:list(4))./U;
    Mol_Npelc = y(list(4)+1:list(5))./U;
    Mol_e     = y(length(y)-2)./U;
    MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc);sum(Mol_e);];
    DenSp=MolSp.*molwSp;

    Moms = sum(DenSp(1:nSp-1).*RSp(1:nSp-1).*Ttr) + DenSp(nSp)*RSp(nSp)*Te +sum(DenSp)*U*U;
end
    
function error=error_He0(y,list,U,Te) % J/m3
    kb= 1.380649e-23;  
    NA=6.02214076e23;
    molwSp=[0.0280134; 0.0140067;  0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    Mol_N2vib = y(1:list(1))./U;
    Mol_N2elc = y(list(1)+1:list(2))./U;
    Mol_Nelc  = y(list(2)+1:list(3))./U;
    Mol_N2pelc= y(list(3)+1:list(4))./U;
    Mol_Npelc = y(list(4)+1:list(5))./U;
    Mol_e     = y(length(y)-2)./U;
    UHh0=y(length(y)-1);
    UHe0=y(length(y));
    MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc);sum(Mol_e);];
    DenSp=MolSp.*molwSp;


    num_e=Mol_e*NA;    nSp=5;
    He0  = 3/2*num_e*kb*Te + num_e*kb*Te + DenSp(nSp)*U*U/2;
    error= UHe0 - U*He0;
end

function error=error_Hh0(y,list,U,Ttr,Tv_exc,Tv_N2X,...
                        vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np) % J/m3
    NA=6.02214076e23; kb= 1.380649e-23; Runi=NA*kb; nSp=5;
    molwSp=[0.0280134; 0.0140067;  0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    Mol_N2vib = y(1:list(1))./U;
    Mol_N2elc = y(list(1)+1:list(2))./U;
    Mol_Nelc  = y(list(2)+1:list(3))./U;
    Mol_N2pelc= y(list(3)+1:list(4))./U;
    Mol_Npelc = y(list(4)+1:list(5))./U;
    Mol_e     = y(length(y)-2)./U;
    UHh0=y(length(y)-1);
    UHe0=y(length(y));
    MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc);sum(Mol_e);];
    DenSp=MolSp.*molwSp;

%     if Mol_e==0
%         Tv_exc=Tv_N2X;
%     end
    RSp=Runi./molwSp; % J/(mol*K) → J/(K*kg) 

    Hh0 = calc_E0h(DenSp) + calc_Etrh(DenSp,Ttr) +...
          calc_Eve(Tv_exc,...
                   Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,...
                   vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np) +... 
          sum(RSp(1:nSp-1).*Ttr.*DenSp(1:nSp-1)) + sum(DenSp(1:nSp-1))*U*U/2;
    error=UHh0-U*Hh0;
end

