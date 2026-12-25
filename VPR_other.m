function Sor_N2vib=VPR_other(coe,Tc, ...
    E_vib_N2,num_N2vib,par_vib_N2,...
    par_rec,E_rec,num_rec,h0_rec, ...
    par_pro,E_pro,num_pro,h0_pro, ...
    sig) % 1 for rectant,  0 for product

    NA=6.02214076e23;    
    h0Sp=[0; 472440; 1881903; 1509509; 0]./NA; % T=298K, P=1atm J/mol to J/particle 

    % proposed by Annaloro 2014, detailed in 2023 Pereira
%     h = 6.62607e-34; % J/K
    kb= 1.380649e-23; % J⋅K^−1
    Ladders=length(num_N2vib);
    A=coe(1);n=coe(2);Td=coe(3);code=coe(4);
    if A==0
        A=coe(5);
    end
%     deltaEv=vib_lad_N2(:,1)-E_pro;

%     if sig==1 % N2(X) is the reactant
%         deltaEv=sum(E_pro)-E_vib_N2(:,1)-sum(E_rec);
%     else      % N2(X) is the product
%         deltaEv=E_vib_N2(:,1)+sum(E_pro)-sum(E_rec);
%     end

    if sig==1 % N2(X) is the reactant
        deltaEv=E_vib_N2(:,1)+sum(E_rec)-sum(E_pro);
    else      % N2(X) is the product
        deltaEv=sum(E_rec)-E_vib_N2(:,1)-sum(E_pro);
    end

    Emax=max(abs(deltaEv));
    E_n=deltaEv; E_p=deltaEv;

    for i=1: length(deltaEv)
        if deltaEv(i)<0
            E_p(i)=Emax;
        else
            E_n(i)=Emax;
        end
    end
    deltaEv_n_min=min(abs(E_n));
    deltaEv_p_min=min(abs(E_p));

    H_Ev_n=zeros(Ladders,1);
    H_Ev_p=zeros(Ladders,1);
    for i=1:length(deltaEv)
        if deltaEv(i)>0
            H_Ev_n(i)=0;
            H_Ev_p(i)=1;
        else
            H_Ev_n(i)=1;
            H_Ev_p(i)=0;
        end
    end

    count=abs(deltaEv)./deltaEv_n_min.*exp(deltaEv/kb/Tc).*H_Ev_n+...
        deltaEv_p_min./abs(deltaEv).*H_Ev_p;

    if sig==1 % N2(X) is the reactant
        Q_vib=exp(-(E_vib_N2(:,1)-E_vib_N2(1,1))/kb/Tc);
        Zv=sum(Q_vib);
        num_frac=Q_vib./Zv;
%         num_frac=1;
        B=A*exp(-Td/Tc)/sum(count)./num_frac;
    else      % N2(X) is the product
        B=A*exp(-Td/Tc)/sum(count);
    end

    Av=B.*(abs(deltaEv)./deltaEv_n_min.*H_Ev_n+deltaEv_p_min./abs(deltaEv).*H_Ev_p);
    Eav=-deltaEv.*H_Ev_n;
    Tdv=Eav/kb;
    kf=Ratecoe(Tc,Av,n,Tdv,code);

    %%%%%%%%%%%%%%%%%%%%%%% vib source calculation %%%%%%%%%%%%%%%%%%%%%%%%%%
    kback=zeros(Ladders,1);
    column=zeros(2,1);
    column(:)=1; 

    if sig==1 % N2(X) is the reactant
%         par_rec_real=par_rec; E_rec_real=E_rec;
        for i=1:Ladders  
            par_rec_real= [par_vib_N2;  par_rec];
            E_rec_real = [E_vib_N2(i,1); E_rec];
            react  =[par_rec_real   E_rec_real   column]; % partition, energy, stoichiometric
            product=[par_pro        E_pro        column];
            kback(i)=kf(i)/Keq_DB(Tc,react,product);
        end
        numre=cumprod(num_rec);
        numrec=num_N2vib.*numre(size(numre,1));
        numpro=cumprod(num_pro);
        Sor_N2vib=kback.*numpro(size(numpro,1))-kf.*numrec;

    else      % N2(X) is the product
        for i=1:Ladders  
            par_pro_real= [par_vib_N2;  par_pro];
            E_pro_real = [E_vib_N2(i,1); E_pro];
            react  =[par_rec        E_rec          column];
            product=[par_pro_real   E_pro_real     column];
            kback(i)=kf(i)/Keq_DB(Tc,react,product);
        end
        numpr=cumprod(num_pro);
        numpro=num_N2vib.*numpr(size(numpr,1));
        numrec=cumprod(num_rec);
        Sor_N2vib=kback.*numpro-kf.*numrec(size(numrec,1));
    end

end

